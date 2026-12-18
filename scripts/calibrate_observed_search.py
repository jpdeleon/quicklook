"""Validate periodic searches with paired injections in cached TESS SPOC photometry."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
from itertools import pairwise
from math import isfinite, sqrt
from pathlib import Path
import re
from types import SimpleNamespace

from loguru import logger
import numpy as np

from quicklook.ttv_gp import integrated_trapezoid
from scripts.benchmark_search_models import prepare_search, spoc_curve

SEED = 1242026
OLD_TARGETS = {172370679, 260128333, 350618622, 464646604}
STRATA = (
    (20, 2, 12, 8),
    (120, 2, 20, 12),
    (120, 1, 20, 12),
)
DIRECTORY_NAME = re.compile(r"tess\d+-s(\d+)-(\d+)-\d+-[a-z](_fast)?")
MODES = ("biweight", "gp-joint")
THRESHOLDS = (*range(5, 21), 25, 30, 40, float("inf"))
FALSE_SECONDARY_BUDGET = 0.10
PERIOD_MIN = 0.8
PERIOD_MAX = 12


@dataclass(frozen=True)
class Target:
    tic: int
    cadence: int
    sectors: int
    split: str
    files: tuple[Path, ...]


@dataclass(frozen=True)
class Transit:
    period: float
    epoch: float
    duration: float
    depth: float


def select_targets(cache, strata=STRATA, excluded=()):
    """Draw unique TICs deterministically, using consecutive sectors for stitched data."""
    candidates = defaultdict(dict)
    for directory in sorted(cache.iterdir()):
        match = DIRECTORY_NAME.fullmatch(directory.name)
        if match:
            sector, tic, fast = match.groups()
            cadence = 20 if fast else 120
            suffix = "-lc.fits" if fast else "_lc.fits"
            candidates[cadence, int(tic)][int(sector)] = directory / (directory.name + suffix)

    rng = np.random.default_rng(SEED)
    used = OLD_TARGETS.union(excluded)
    for cadence, sectors, calibration, holdout in strata:
        tics = sorted(tic for c, tic in candidates if c == cadence)
        selected = []
        for tic in rng.permutation(tics):
            tic = int(tic)
            if tic in used:
                continue
            files = candidates[cadence, tic]
            sector_numbers = sorted(files)
            groups = (
                [(sector,) for sector in sector_numbers]
                if sectors == 1
                else [(a, b) for a, b in pairwise(sector_numbers) if b == a + 1]
            )
            for index in rng.permutation(len(groups)):
                paths = tuple(files[sector] for sector in groups[index])
                if all(path.is_file() for path in paths):
                    split = "calibration" if len(selected) < calibration else "holdout"
                    selected.append(Target(tic, cadence, sectors, split, paths))
                    used.add(tic)
                    break
            if len(selected) == calibration + holdout:
                break
        if len(selected) != calibration + holdout:
            raise ValueError(f"Insufficient {cadence} s, {sectors}-sector targets")
        yield from selected


def write_manifest(path, targets):
    with path.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("tic", "cadence", "sectors", "split", "fits"))
        for target in targets:
            writer.writerow(
                (
                    target.tic,
                    target.cadence,
                    target.sectors,
                    target.split,
                    ",".join(file.parent.name + "/" + file.name for file in target.files),
                )
            )


def read_manifest(path, cache):
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            yield Target(
                int(row["tic"]),
                int(row["cadence"]),
                int(row["sectors"]),
                row["split"],
                tuple(cache / file for file in row["fits"].split(",")),
            )


class InsufficientCoverage(ValueError):
    """The available cadences cannot support the requested injection."""


def draw_transit(rng, time, period_range, duration_range, depth_range, primary=None):
    for _ in range(1000):
        period = rng.uniform(*period_range)
        if primary is not None and any(
            abs(period / primary.period / ratio - 1) < 0.04 for ratio in (1, 1.5, 2, 3, 4)
        ):
            continue
        epoch = time[0] + rng.uniform(0, period)
        duration = rng.uniform(*duration_range) / 1440
        depth = rng.uniform(*depth_range) / 1000
        phase = (time - epoch) / period
        events = np.rint(phase)
        inside = np.abs(phase - events) * period < duration / 2
        if np.unique(events[inside]).size < 3:
            continue
        if primary is not None:
            offset = np.abs(
                (time[inside] - primary.epoch + primary.period / 2) % primary.period
                - primary.period / 2
            )
            unmasked = offset > primary.duration * 0.6
            if np.unique(events[inside][unmasked]).size < 3 or np.mean(unmasked) < 0.8:
                continue
        return Transit(period, epoch, duration, depth)
    raise InsufficientCoverage("Could not draw a covered transit injection")


def inject(lc, time, transit, cadence):
    result = lc.copy()
    centers = transit.epoch + np.rint((time - transit.epoch) / transit.period) * transit.period
    result.flux *= 1 - transit.depth * integrated_trapezoid(
        time, centers, transit.duration, cadence / 86400
    )
    return result


def matches(candidate, injection):
    if candidate is None:
        return False
    period_ok = abs(candidate.period / injection.period - 1) <= 0.01
    phase_error = abs(
        (candidate.T0 - injection.epoch + injection.period / 2) % injection.period
        - injection.period / 2
    )
    return bool(period_ok and phase_error <= injection.duration / 2)


def prepare_injections(target):
    raw, cadence, sectors, source, _, _ = spoc_curve(target.files)
    if (cadence, sectors) != (target.cadence, target.sectors):
        raise ValueError(f"FITS metadata for TIC {target.tic} disagrees with its manifest")
    time = raw.time.value
    rng = np.random.default_rng(np.random.SeedSequence([SEED, target.tic]))
    primary = draw_transit(rng, time, (1.8, 3.7), (70, 120), (2.5, 5.0))
    secondary = draw_transit(rng, time, (4.2, 8.5), (60, 130), (0.6, 2.4), primary)
    return raw, cadence, sectors, source, primary, secondary


def score_target(target):
    raw, cadence, sectors, source, primary, secondary = prepare_injections(target)
    time = raw.time.value
    single = inject(raw, time, primary, cadence)
    double = inject(single, time, secondary, cadence)
    args = SimpleNamespace(
        period_min=PERIOD_MIN, period_max=PERIOD_MAX, full_period_range=False, threads=1
    )
    rows = []
    for mode in MODES:
        for scenario, light_curve in (("native", raw), ("single", single), ("double", double)):
            ql = prepare_search(light_curve, mode, args)
            if mode == "biweight":
                ql.flat_lc, _ = ql.flatten_raw_lc()
            # Evaluate the current primary gate once. Apply secondary thresholds
            # to the returned candidate so every cutoff sees the same masked search.
            ql.run_tls()
            first, *rest = ql.run_iterative_tls(min_sde=5, max_planets=2)
            second = rest[0] if rest else None
            rows.append(
                {
                    "tic": target.tic,
                    "source": source,
                    "split": target.split,
                    "cadence_seconds": cadence,
                    "sectors": sectors,
                    "samples": len(raw),
                    "mode": mode,
                    "scenario": scenario,
                    "primary_injected_period": primary.period if scenario != "native" else "",
                    "primary_injected_epoch": primary.epoch if scenario != "native" else "",
                    "primary_injected_duration_minutes": primary.duration * 1440
                    if scenario != "native"
                    else "",
                    "primary_injected_depth_ppt": primary.depth * 1000
                    if scenario != "native"
                    else "",
                    "secondary_injected_period": secondary.period if scenario == "double" else "",
                    "secondary_injected_epoch": secondary.epoch if scenario == "double" else "",
                    "secondary_injected_duration_minutes": secondary.duration * 1440
                    if scenario == "double"
                    else "",
                    "secondary_injected_depth_ppt": secondary.depth * 1000
                    if scenario == "double"
                    else "",
                    "primary_period": first.period,
                    "primary_epoch": first.T0,
                    "primary_sde": first.SDE,
                    "primary_matched": matches(first, primary) if scenario != "native" else "",
                    "secondary_period": second.period if second is not None else "",
                    "secondary_epoch": second.T0 if second is not None else "",
                    "secondary_sde": second.SDE if second is not None else "",
                    "secondary_matched": matches(second, secondary) if scenario == "double" else "",
                    "primary_is_secondary": matches(first, secondary)
                    if scenario == "double"
                    else "",
                    "secondary_is_primary": matches(second, primary)
                    if scenario == "double"
                    else "",
                }
            )
    return rows


def accepted(row, threshold, policy):
    primary_cut = threshold if policy == "shared" else 5
    return (
        float(row["primary_sde"]) >= primary_cut
        and bool(row["secondary_sde"])
        and isfinite(float(row["secondary_sde"]))
        and float(row["secondary_sde"]) >= threshold
    )


def eligible(rows, scenario):
    return [
        row
        for row in rows
        if row["scenario"] == scenario
        and (scenario == "native" or row["primary_matched"] == "True")
        and float(row["primary_sde"]) >= 5
    ]


def counts(rows, threshold, policy):
    singles = eligible(rows, "single")
    doubles = eligible(rows, "double")
    natives = eligible(rows, "native")
    accepted_controls = sum(accepted(row, threshold, policy) for row in singles)
    recovered_seconds = sum(
        accepted(row, threshold, policy) and row["secondary_matched"] == "True" for row in doubles
    )
    unmatched_seconds = sum(
        accepted(row, threshold, policy) and row["secondary_matched"] == "False" for row in doubles
    )
    return {
        "control_trials": len(singles),
        "control_candidates": accepted_controls,
        "double_trials": len(doubles),
        "secondary_recoveries": recovered_seconds,
        "double_unmatched_candidates": unmatched_seconds,
        "native_trials": len(natives),
        "native_secondary_candidates": sum(accepted(row, threshold, policy) for row in natives),
    }


def wilson(successes, trials):
    if not trials:
        return "n/a"
    fraction = successes / trials
    z = 1.959963984540054
    denominator = 1 + z * z / trials
    center = (fraction + z * z / (2 * trials)) / denominator
    half = z * sqrt(fraction * (1 - fraction) / trials + z * z / (4 * trials**2)) / denominator
    return f"{successes}/{trials} ({fraction:.1%}, 95% CI {max(0, center - half):.1%}–{center + half:.1%})"


def summarize(targets, source, sweep_file):
    with source.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = {
        (str(target.tic), target.split, mode, scenario)
        for target in targets
        for mode in MODES
        for scenario in ("native", "single", "double")
    }
    recorded = {(r["tic"], r["split"], r["mode"], r["scenario"]) for r in rows}
    if recorded != expected or len(rows) != len(expected):
        raise ValueError(
            f"Incomplete or duplicate run records. Expected {len(expected)}, got {len(rows)}."
        )
    splits = ("calibration", "holdout")
    policies = ("shared", "secondary-only")
    sweeps = []
    for mode in MODES:
        for policy in policies:
            by_split = {
                split: [r for r in rows if r["mode"] == mode and r["split"] == split]
                for split in splits
            }
            calibration = [counts(by_split["calibration"], cut, policy) for cut in THRESHOLDS]
            selected = next(
                cut
                for cut, metrics in zip(THRESHOLDS, calibration)
                if metrics["control_trials"]
                and metrics["control_candidates"] / metrics["control_trials"]
                <= FALSE_SECONDARY_BUDGET
            )
            print(f"\n{mode} | {policy} | calibrated SDE >= {selected}")
            for split in splits:
                for cut in THRESHOLDS:
                    metric = counts(by_split[split], cut, policy)
                    sweeps.append(
                        {
                            "mode": mode,
                            "policy": policy,
                            "split": split,
                            "threshold": cut,
                            "selected_on_calibration": cut == selected,
                            **metric,
                        }
                    )
                    if cut in (5, selected):
                        control = wilson(metric["control_candidates"], metric["control_trials"])
                        second = wilson(metric["secondary_recoveries"], metric["double_trials"])
                        print(
                            f"  {split} SDE {cut} | control {control} | recovered secondary {second} | "
                            f"unmatched doubles {metric['double_unmatched_candidates']} | "
                            f"native {metric['native_secondary_candidates']}/{metric['native_trials']}"
                        )
    with sweep_file.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(sweeps[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(sweeps)

    for split in (*splits, "all"):
        print(f"\nPrimary recovery, {split}")
        groups = [
            ("all", rows),
            *[
                (
                    f"{cadence}s/{sectors}",
                    [
                        r
                        for r in rows
                        if int(r["cadence_seconds"]) == cadence and int(r["sectors"]) == sectors
                    ],
                )
                for cadence, sectors, _, _ in STRATA
            ],
        ]
        for label, group in groups:
            for mode in MODES:
                for scenario in ("single", "double"):
                    subset = [
                        r
                        for r in group
                        if r["mode"] == mode
                        and r["scenario"] == scenario
                        and (split == "all" or r["split"] == split)
                    ]
                    recovered = sum(r["primary_matched"] == "True" for r in subset)
                    print(
                        f"  {label} {mode} {scenario}: {recovered}/{len(subset)} matched, "
                        f"{len(eligible(subset, scenario))} also pass SDE 5, "
                        f"{sum(r['primary_is_secondary'] == 'True' for r in subset)} secondary first"
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path, help="Lightkurve mastDownload/TESS cache")
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--select", action="store_true", help="Create a fresh target manifest")
    parser.add_argument(
        "--summarize",
        type=Path,
        metavar="SWEEP_CSV",
        help="Read completed results and write the threshold sweep",
    )
    args = parser.parse_args()
    if args.select:
        write_manifest(args.manifest, select_targets(args.cache))
    targets = list(read_manifest(args.manifest, args.cache))
    if not targets or len({target.tic for target in targets}) != len(targets):
        parser.error("The manifest must have distinct TIC IDs")
    if args.summarize:
        summarize(targets, args.output, args.summarize)
        return
    # This benchmark compares the CPU search models and keeps the backend
    # constant between the primary and masked biweight searches.
    from quicklook import tql

    if tql._get_gpu_tls() is not None:
        parser.error("Run with CUDA_VISIBLE_DEVICES='' for the CPU comparison")
    logger.disable("quicklook")

    with args.output.open("w", newline="") as output, ProcessPoolExecutor(args.workers) as executor:
        writer = None
        for rows in executor.map(score_target, targets):
            if writer is None:
                writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
            writer.writerows(rows)
            output.flush()
            print(f"TIC {rows[0]['tic']} {rows[0]['split']}", flush=True)


if __name__ == "__main__":
    main()
