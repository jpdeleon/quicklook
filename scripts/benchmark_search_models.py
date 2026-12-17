"""Paired injection/recovery benchmark for the periodic search in issue #123.

From the repository root, run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m scripts.benchmark_search_models results.csv. Optional --fits paths
add individual SPOC light curves or comma-separated sectors of the same star.
"""

import argparse
import csv
from itertools import chain, product
from pathlib import Path
from time import perf_counter

from astropy.time import Time
import lightkurve as lk
from loguru import logger
import numpy as np

from quicklook.long_period import default_period_ceiling
from quicklook.tql import DEFAULT_PERIOD_MIN, TessQuickLook, _get_gpu_tls
from quicklook.ttv_gp import integrated_trapezoid


# No-injection control. Not "null", which pandas.read_csv reads as missing.
CONTROL = "none"
INJECTIONS = {
    CONTROL: (0, 90),
    "shallow": (0.00045, 90),
    "short": (0.0012, 30),
    "strong": (0.0025, 120),
}


def simulated_curve(activity, cadence, sectors, seed):
    rng = np.random.default_rng(seed)
    step = cadence / 86400
    t = np.concatenate([start + np.arange(0, 25, step) for start in (np.array([0, 35])[:sectors])])
    t = t[((t % 35 < 12) | (t % 35 > 13)) & (rng.random(len(t)) > 0.04)]
    amplitude = 0.007 if activity == "active" else 0.00015
    rotation = rng.uniform(2.1, 4.5)
    phase = rng.uniform(0, 2 * np.pi)
    variability = amplitude * (
        (1 + 0.25 * np.sin(2 * np.pi * t / 16)) * np.sin(2 * np.pi * t / rotation + phase)
        + 0.25 * np.sin(4 * np.pi * t / rotation - phase)
    )
    noise_grid = np.arange(0, 61, 0.055)
    correlated = np.interp(t, noise_grid, rng.normal(0, 0.00025, len(noise_grid)))
    noise = 0.0011 * np.sqrt(120 / cadence)
    flux = 1 + variability + correlated + rng.normal(0, noise, len(t))
    if sectors > 1:
        flux[t >= 35] *= 1.003
    return lk.LightCurve(
        time=Time(t + 2000, format="btjd", scale="tdb"),
        flux=flux,
        flux_err=np.full(len(t), noise),
    )


def spoc_curve(paths):
    curves = [lk.read(path, quality_bitmask="hard").remove_nans().normalize() for path in paths]
    tic = {lc.meta["TICID"] for lc in curves}
    if len(tic) != 1:
        raise ValueError("Stitched FITS inputs must be sectors of the same target")
    raw = lk.LightCurveCollection(curves).stitch(corrector_func=lambda lc: lc)
    raw.sort("time")
    cadence = round(float(np.median(np.diff(raw.time.value))) * 86400)
    source = f"TIC{tic.pop()}-s" + "-".join(str(lc.sector) for lc in curves)
    return raw, cadence, len(paths), source, "unclassified", 0


def prepare_search(raw, mode, args):
    """Configure the production search for already prepared benchmark photometry."""
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.raw_lc = raw
    ql.verbose = False
    ql.flatten_method = mode
    ql.pipeline = "spoc"
    ql.tmask = np.zeros(len(raw), dtype=bool)
    ql._use_rotation_aware_window = True
    ql.window_length = 0.5
    ql.gp_kernel = "periodic_auto"
    ql.gp_kernel_size = 5
    ql.gp_segment_gap = None
    ql.edge_cutoff = 0.1
    ql.joint_edge_cutoff = 0.0
    ql.sigma_clip_flat = None
    ql.tls_use_threads = args.threads
    ql.use_star_priors = False
    ceiling = default_period_ceiling(float(np.ptp(raw.time.value)))
    ql.Porb_min = DEFAULT_PERIOD_MIN if args.full_period_range else args.period_min
    ql.Porb_max = ceiling if args.full_period_range else args.period_max
    ql.Prot_search_limits = (DEFAULT_PERIOD_MIN, ceiling)
    return ql


def run_search(raw, mode, args, iterative_control):
    ql = prepare_search(raw, mode, args)
    start = perf_counter()
    if mode == "biweight":
        ql.flat_lc, _ = ql.flatten_raw_lc()
        # As in production (TessQuickLook.__init__), only the flattened path
        # refines the ceiling from its edge-trimmed baseline; gp-joint keeps
        # the raw-baseline ceiling because it has no edge cutoff by default.
        if args.full_period_range:
            ql.Porb_max = default_period_ceiling(float(np.ptp(ql.flat_lc.time.value)))
    ql.run_tls()
    elapsed = perf_counter() - start
    n_flat = int(np.isfinite(ql.flat_lc.flux.value).sum())
    extra = None
    if iterative_control:
        extra = len(ql.run_iterative_tls(min_sde=5, max_planets=2)) - 1
    return ql.tls_results, elapsed, n_flat, extra


def measure(raw, cadence, sectors, source, activity, seed, args):
    time = raw.time.value
    rng = np.random.default_rng(seed + 17201)
    period = rng.uniform(2.3, 4.8)
    t0 = time[0] + rng.uniform(0, period)
    nearest_center = t0 + np.rint((time - t0) / period) * period
    for signal in args.signals:
        depth, minutes = INJECTIONS[signal]
        duration = minutes / 1440
        lc = raw.copy()
        lc.flux *= 1 - depth * integrated_trapezoid(time, nearest_center, duration, cadence / 86400)
        if depth and np.unique(nearest_center[abs(time - nearest_center) < duration / 2]).size < 2:
            raise ValueError(
                f"Injection {source}/{seed}/{signal} has fewer than two observed events"
            )
        modes = ("biweight", "gp-joint") if seed % 2 == 0 else ("gp-joint", "biweight")
        for mode in modes:
            result, elapsed, n_flat, extra = run_search(
                lc, mode, args, iterative_control=args.iterative_control and signal == "strong"
            )
            phase_error = abs((result.T0 - t0 + period / 2) % period - period / 2)
            yield {
                "source": source,
                "activity": activity,
                "cadence_seconds": cadence,
                "sectors": sectors,
                "seed": seed,
                "signal": signal,
                "mode": mode,
                "injected_period_days": period if depth else "",
                "injected_duration_minutes": minutes if depth else "",
                "injected_depth_ppt": depth * 1000,
                "period_days": result.period,
                "duration_minutes": result.duration * 1440,
                "depth_ppt": result.depth_fraction * 1000,
                "sde": result.SDE,
                "epoch_error_minutes": phase_error * 1440 if depth else "",
                "recovered": bool(
                    depth
                    and abs(result.period - period) <= 0.01 * period
                    and phase_error <= duration / 2
                ),
                "iterative_sde_pass": bool(result.SDE >= 5),
                "rank_sde_pass": bool(result.SDE > 5),
                "elapsed_seconds": elapsed,
                "n_raw": len(raw),
                "n_flat": n_flat,
                "extra_iterative_candidate": extra,
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument(
        "--dataset",
        default="synthetic",
        help="Label written to every row, e.g. synthetic, observed, iterative, "
        "full-range or cold-pilot, so separate runs can be concatenated.",
    )
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--period-min", type=float, default=0.8)
    parser.add_argument("--period-max", type=float, default=12)
    parser.add_argument("--full-period-range", action="store_true")
    parser.add_argument(
        "--iterative-control",
        action="store_true",
        help="Re-search after masking the best candidate in each single strong injection.",
    )
    parser.add_argument("--cadences", type=int, nargs="+", default=[120, 20])
    parser.add_argument("--sectors", type=int, nargs="+", choices=[1, 2], default=[1, 2])
    parser.add_argument(
        "--activity", nargs="+", choices=["quiet", "active"], default=["quiet", "active"]
    )
    parser.add_argument("--signals", nargs="+", choices=INJECTIONS, default=list(INJECTIONS))
    parser.add_argument("--fits", action="append", default=[])
    args = parser.parse_args()
    gpu = _get_gpu_tls() is not None
    print(f"GTLS available: {gpu}", flush=True)

    simulated = (
        (
            simulated_curve(activity, cadence, sectors, seed),
            cadence,
            sectors,
            "simulated",
            activity,
            seed,
        )
        for cadence, sectors, activity, seed in product(
            args.cadences, args.sectors, args.activity, range(args.replicates)
        )
    )
    observed = (spoc_curve(group.split(",")) for group in args.fits)
    with args.output.open("w", newline="") as output:
        writer = None
        for raw, cadence, sectors, source, activity, seed in chain(simulated, observed):
            for row in measure(raw, cadence, sectors, source, activity, seed, args):
                labelled = {"dataset": args.dataset, "gtls_available": gpu, **row}
                if writer is None:
                    writer = csv.DictWriter(output, fieldnames=list(labelled))
                    writer.writeheader()
                writer.writerow(labelled)
                output.flush()


if __name__ == "__main__":
    # On a CUDA host keep Quicklook's logs, so a GTLS -> CPU fallback is visible
    # next to the timings it would distort; on CPU hosts they are just noise.
    # Done here, not in main(), so an in-process call (tests) keeps its logging.
    if _get_gpu_tls() is None:
        logger.disable("quicklook")
    main()
