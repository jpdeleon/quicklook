"""Single-target, catalog-seeded transit search in detached eclipsing binaries."""

from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from scipy.optimize import least_squares
from scipy.stats import binned_statistic

from .circumbinary_diagnostics import eclipse_diagnostics, measure_dip, write_figures
from .single_event import single_event_search
from .single_event_detrend import detrend


def phase_distance(phase, center):
    return (phase - center + 0.5) % 1 - 0.5


def eclipse_seed(time, flux, prior):
    period, epoch = prior.get("period_days"), prior.get("epoch_bjd")
    if (period is None) != (epoch is None):
        raise ValueError("Supply both period_days and epoch_bjd, or neither")
    if period is None:
        bls = BoxLeastSquares(time - time[0], flux)
        power = bls.autopower(
            [0.06, 0.12, 0.24],
            minimum_period=0.6,
            maximum_period=min(100.0, np.ptp(time) / 2),
            frequency_factor=5,
        )
        i = np.nanargmax(power.power)
        period, epoch = power.period[i], time[0] + power.transit_time[i]
        # Alternating eclipse depths can give a half-period detection.
        cycle = np.rint((time - epoch) / period).astype(int)
        near = abs(time - epoch - cycle * period) < power.duration[i] / 3
        groups = [flux[near & (cycle % 2 == j)] for j in (0, 1)]
        if min(map(len, groups)) >= 5:
            depths = np.array([1 - np.median(group) for group in groups])
            noise = 1.4826 * np.median(abs(flux - np.median(flux)))
            if min(depths) > 3 * noise and abs(np.diff(depths)[0]) > 4 * noise:
                epoch += period * np.argmax(depths)
                period *= 2
    if not np.isfinite(period) or period <= 0 or not np.isfinite(epoch) or epoch < 2400000:
        raise ValueError("Expected a positive binary period and a full BJD_TDB epoch")
    epoch += np.rint((np.median(time) - epoch) / period) * period
    phase = ((time - epoch) / period) % 1
    nbin = int(np.clip(period / np.median(np.diff(time)), 64, 1024))
    profile, edges, _ = binned_statistic(phase, flux, statistic="median", bins=nbin, range=(0, 1))
    centers = (edges[1:] + edges[:-1]) / 2
    secondary = prior.get("secondary_phase")
    if secondary is None:
        allowed = (abs(phase_distance(centers, 0)) > 0.065) & np.isfinite(profile)
        if not np.any(allowed):
            raise ValueError("Insufficient binary phase coverage")
        secondary = centers[allowed][np.argmin(profile[allowed])]
    if not 0 < secondary < 1:
        raise ValueError("secondary_phase must be strictly between 0 and 1")
    widths, depths = [], []
    for center in (0, secondary):
        dx = abs(phase_distance(centers, center))
        local = (dx < min(0.1, abs(phase_distance(secondary, 0)) / 2)) & np.isfinite(profile)
        if not local.any():
            raise ValueError("No data in an expected eclipse window")
        depth = 1 - np.min(profile[local])
        in_eclipse = local & (profile < 1 - 0.1 * depth)
        widths.append(max(2 / nbin, np.sum(in_eclipse) / nbin))
        depths.append(max(1e-5, depth))
    return period, epoch, secondary, np.array(widths), depths


def fit_binary(time, flux, error, exposure, prior):
    try:
        import pizzetti
    except ImportError as exc:
        raise ImportError(
            "Install quicklook-package[precession] for the pizzetti eclipse model"
        ) from exc

    period, epoch, sec_phase, widths, depths = eclipse_seed(time, flux, prior)
    t = time - epoch
    phase = t / period
    fit = (abs(phase_distance(phase, 0)) < widths[0] * 1.8) | (
        abs(phase_distance(phase, sec_phase)) < widths[1] * 1.8
    )
    if fit.sum() < 25:
        raise ValueError("Insufficient eclipse coverage for a joint binary fit")
    params = pizzetti.TransitParams()
    params.t0, params.per, params.rp, params.a = 0.0, period, 0.8, 10.0
    params.inc, params.ecc, params.w = 88.0, 0.0, 90.0
    params.limb_dark, params.u = "quadratic", [0.35, 0.25]

    def evaluators(times, exposures):
        models = []
        for exp in np.unique(exposures):
            group = exposures == exp
            models.append(
                (
                    group,
                    pizzetti.TransitModel(
                        params, times[group], supersample_factor=7, exp_time=float(exp)
                    ),
                )
            )
        return models

    def inclination(rsum, impact, ecc, omega):
        # Impact is the projected center separation at primary conjunction in
        # units of R_A + R_B. Values below one keep an eclipsing solution.
        cos_i = impact * rsum * (1 + ecc * np.sin(np.radians(omega))) / (1 - ecc**2)
        return np.degrees(np.arccos(np.clip(cos_i, 0, 1)))

    def evaluate(theta, models, size):
        dt, dp, periastron_fill, k, impact, ecc, omega, light = theta
        rsum = periastron_fill * (1 - ecc)
        inc = inclination(rsum, impact, ecc, omega)
        params.per, params.ecc, params.inc = period + dp, ecc, inc
        result = np.empty(size)
        for group, model in models:
            params.w, params.t0 = omega, dt
            params.a, params.rp = (1 + k) / rsum, k
            v_a = model.light_curve(params)
            secondary_time = model.get_t_secondary(params)
            params.w, params.t0 = (omega + 180) % 360, secondary_time
            params.a, params.rp = (1 + k) / (rsum * k), 1 / k
            v_b = model.light_curve(params)
            result[group] = (v_a + light * v_b) / (1 + light)
        return result

    models = evaluators(t[fit], exposure[fit])

    def residual(theta):
        return (evaluate(theta, models, fit.sum()) - flux[fit]) / error[fit]

    # Eclipse separation constrains e cos(w); catalog geometry, when available,
    # supplies initial values. Photometry alone may leave degenerate solutions.
    ecos = np.pi * (sec_phase - 0.5) / 2
    esin = (widths[1] - widths[0]) / sum(widths)
    duration = max(widths) * period
    dp_limit = min(0.1 * period, duration / max(1, np.ptp(time) / period))
    lower = [-duration, -dp_limit, 0.001, 0.05, 0, 0, -360, 0.001]
    upper = [duration, dp_limit, 0.999, 5, 0.999, 0.94, 360, 100]
    rsum = np.clip(prior.get("radius_sum_over_a", np.pi * np.mean(widths)), lower[2], upper[2])
    ecc = np.clip(prior.get("eccentricity", np.hypot(ecos, esin)), lower[5], upper[5])
    omega = prior.get("omega_deg", np.degrees(np.arctan2(esin, ecos)))
    cos_inc = np.cos(np.radians(prior.get("inclination_deg", 89)))
    impact = cos_inc * (1 - ecc**2) / (rsum * (1 + ecc * np.sin(np.radians(omega))))
    # Start inside both eclipse chords, including when catalog inclination
    # and photometric radius estimates come from different solutions.
    esin_seed = ecc * np.sin(np.radians(omega))
    initial_limit = 0.85 * min(1.0, (1 - esin_seed) / (1 + esin_seed))
    x0 = [
        0,
        0,
        rsum / (1 - ecc),
        prior.get("radius_ratio", np.sqrt(depths[0] * (1 + depths[1] / depths[0]))),
        min(impact, initial_limit),
        ecc,
        omega,
        prior.get("flux_ratio", depths[1] / depths[0]),
    ]
    starts = [x0]
    # A shallow pair of eclipses can be produced by grazing, similarly bright
    # stars. Near contact the overlapping disk area scales with penetration
    # to the 3/2 power. Seed that solution independently of uncertain widths.
    grazing = x0.copy()
    grazing[3] = prior.get("radius_ratio", 0.95)
    grazing[4] = np.clip(1 - (max(depths) / 0.6) ** (2 / 3), 0.1, 0.97)
    grazing[5] = min(abs(ecos), 0.9)
    grazing[6] = 0 if ecos >= 0 else 180
    chord = np.sqrt(1 - grazing[4] ** 2)
    grazing[2] = np.pi * np.mean(widths) / (chord * (1 - grazing[5]))
    starts.append(grazing)
    fits = []
    for start in starts:
        initial = np.clip(start, np.array(lower) + 1e-7, np.array(upper) - 1e-7)
        solution = least_squares(
            residual,
            initial,
            bounds=(lower, upper),
            x_scale="jac",
            loss="soft_l1",
            f_scale=5,
            ftol=1e-6,
            max_nfev=250,
        )
        if solution.success:
            fits.append(solution)
    if not fits:
        raise ValueError("Binary fit did not converge")
    solution = min(fits, key=lambda result: result.cost)
    dt, dp, periastron_fill, k, impact, ecc, omega, light = solution.x
    rsum = periastron_fill * (1 - ecc)
    inc = inclination(rsum, impact, ecc, omega)
    curve = evaluate(solution.x, evaluators(t, exposure), len(t))
    if 1 - np.min(curve) < 3 * np.median(error):
        raise ValueError("No resolved binary eclipse in the fitted model")
    params.w, params.t0 = omega, dt
    secondary_time = models[0][1].get_t_secondary(params)
    return curve, dict(
        secondary_phase=((secondary_time - dt) / params.per) % 1,
        epoch_bjd=epoch + dt,
        period_days=period + dp,
        radius_sum_over_a=rsum,
        radius_ratio=k,
        inclination_deg=inc,
        eccentricity=ecc,
        omega_deg=omega,
        flux_ratio=light,
    )


def local_depth(values, inside, flank):
    core = values[inside & np.isfinite(values)]
    baseline = values[flank & np.isfinite(values)]
    if min(len(core), len(baseline)) < 3 or np.median(baseline) <= 0:
        return None
    return float(1 - np.median(core) / np.median(baseline))


def chunk_detections(time, residual, independent, eclipse):
    """Pair detections within a chunk, keeping residual timings when available."""
    residual_events = single_event_search(time, residual).events
    masked_events = []
    for event in single_event_search(time, independent).events:
        inside = abs(time - event.t0) <= event.duration / 2
        if inside.any() and not eclipse[inside].any():
            masked_events.append(event)

    # Require each center to fall within the other event's transit window.
    pairs = sorted(
        (abs(r.t0 - m.t0), i, j)
        for i, r in enumerate(residual_events)
        for j, m in enumerate(masked_events)
        if abs(r.t0 - m.t0) <= min(r.duration, m.duration) / 2
    )
    paired = {}
    used = set()
    for _, i, j in pairs:
        if i not in paired and j not in used:
            paired[i] = j
            used.add(j)
    for i, event in enumerate(residual_events):
        yield event, "residual", masked_events[paired[i]] if i in paired else None
    for j, event in enumerate(masked_events):
        if j not in used:
            yield event, "masked", event


def search(frame, sources, prior):
    time = frame.time.to_numpy()
    flux = frame.flux.to_numpy()
    error = frame.error.to_numpy().copy()
    flat = np.empty(len(time))
    exposure = np.array([s["exposure_days"] for s in sources])[frame.source]
    chunks = []
    for _, group in frame.groupby("source"):
        indices = group.index.to_numpy()
        for idx in np.split(indices, np.where(np.diff(time[indices]) > 0.5)[0] + 1):
            if len(idx) < 20:
                flat[idx] = np.nan
                continue
            chunks.append(idx)
            trend = (
                pd.Series(flux[idx])
                .rolling(max(5, round(3 / exposure[idx[0]])), center=True, min_periods=1)
                .median()
                .to_numpy()
            )
            flat[idx] = flux[idx] / trend
            error[idx] /= trend
    good = np.isfinite(flat + error) & (error > 0)
    if good.sum() < 50:
        raise ValueError("Insufficient valid photometry")
    model = np.full(len(time), np.nan)
    fit_inputs = (time[good], flat[good], error[good], exposure[good])
    if "period_days" in prior:
        model[good], fit = fit_binary(*fit_inputs, prior)
    else:
        # Nearly equal eclipses can make BLS prefer the half period. Compare
        # both two-star solutions on exactly the same observed cadences.
        p, epoch, *_ = eclipse_seed(time[good], flat[good], prior)
        solutions = []
        for trial in (p, 2 * p):
            if trial > np.ptp(time[good]):
                continue
            try:
                curve, parameters = fit_binary(
                    *fit_inputs, dict(prior, period_days=trial, epoch_bjd=epoch)
                )
            except ValueError:
                continue
            standardized = (flat[good] - curve) / error[good]
            cost = np.sum(np.hypot(1.0, standardized / 5.0) - 1.0)
            solutions.append((cost, curve, parameters))
        if not solutions:
            raise ValueError("Could not fit either binary period alias; supply a catalog ephemeris")
        _, model[good], fit = min(solutions, key=lambda result: result[0])
        fit["trial_periods_days"] = [row[2]["period_days"] for row in solutions]
    frame["binary_model"] = model
    frame["normalized_error"] = error
    frame["normalized_input"] = flat
    mask = model < 1 - 1e-7
    frame["eclipse_mask"] = mask
    residual, comparison = np.full(len(time), np.nan), np.full(len(time), np.nan)
    events = []
    for idx in chunks:
        corrected = flat[idx] + 1 - model[idx]
        residual[idx], _ = detrend(time[idx], corrected, window=3.0)
        independent, _ = detrend(time[idx], flux[idx], window=3.0, mask=mask[idx])
        independent[mask[idx]] = np.nan
        comparison[idx] = independent
        for event, primary, masked in chunk_detections(
            time[idx], residual[idx], independent, mask[idx]
        ):
            inside = abs(time[idx] - event.t0) <= event.duration / 2
            # Independent depth checks use the event window and its adjacent
            # baseline. Missing coverage is explicit in the JSON product.
            flank = (abs(time[idx] - event.t0) > event.duration / 2) & (
                abs(time[idx] - event.t0) <= event.duration * 1.5
            )

            events.append(
                dict(
                    **asdict(event),
                    source=int(frame.source.iloc[idx[0]]),
                    exposure_days=exposure[idx[0]],
                    local_fit=measure_dip(
                        time[idx],
                        residual[idx] if primary == "residual" else independent,
                        error[idx],
                        exposure[idx[0]],
                        event,
                    ),
                    primary_pass=primary,
                    masked_detection=asdict(masked) if masked is not None else None,
                    raw_depth=local_depth(frame.raw_flux.to_numpy()[idx], inside, flank),
                    comparison_depth=local_depth(independent, inside, flank),
                    binary_phase=((event.t0 - fit["epoch_bjd"]) / fit["period_days"]) % 1,
                    eclipse_overlap=bool(np.any(mask[idx][inside])),
                    comparison_points=int(np.isfinite(independent[inside]).sum()),
                )
            )
    frame["residual_flux"], frame["masked_flat_flux"] = residual, comparison
    fit["eclipse_timings"] = eclipse_diagnostics(frame, fit, events)
    return fit, sorted(events, key=lambda event: -event["snr"])


def save_results(path, target, frame, sources, prior, fit, events, overwrite, orbits=None):
    import matplotlib.pyplot as plt
    import os
    import tempfile
    import zipfile

    if orbits is None:
        from .circumbinary_orbits import link_events

        orbits = link_events(frame, fit, events, prior)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as temp:
        archive = Path(temp) / "result.zip"
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=(10, 6), layout="constrained")
        try:
            axes[0].plot(frame.time, frame.normalized_input, ".", ms=1, label="Observed")
            axes[0].plot(frame.time, frame.binary_model, ".", ms=1, label="Binary model")
            axes[0].legend()
            axes[1].plot(frame.time, frame.residual_flux, ".", ms=1, label="Subtracted")
            axes[1].plot(frame.time, frame.masked_flat_flux, ".", ms=1, alpha=0.4, label="Masked")
            for event in events:
                axes[1].axvline(event["t0"], lw=0.5, color="tab:red")
            axes[1].set(xlabel="Time (BJD TDB)", ylabel="Flattened flux")
            axes[0].set(ylabel="Relative flux", title=target)
            axes[1].legend()
            figure = Path(temp) / "lightcurve.png"
            fig.savefig(figure)
            with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as output:
                output.write(figure, figure.name)
                write_figures(output, frame, fit, events)
                output.writestr("lightcurve.csv", frame.to_csv(index=False))
                output.writestr(
                    "search.json",
                    json.dumps(
                        dict(
                            target=target,
                            sources=sources,
                            catalog=prior,
                            binary_fit=fit,
                            orbit_search=orbits,
                            events=events,
                        ),
                        indent=2,
                        allow_nan=False,
                    ),
                )
        finally:
            plt.close(fig)
        if overwrite:
            os.replace(archive, path)
        else:
            os.link(archive, path)
