"""Measure single-event recovery on one archived binary light curve.

Example: python scripts/benchmark_circumbinary.py campaign.fits --out results.json
The injection operates on mission-delivered flux, before Quicklook fits the EB.
"""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from quicklook.circumbinary import search
from quicklook.circumbinary_io import catalog_row, read_curves


def eligible_centers(time, eclipse, duration, exposure, at_edge):
    """Require local coverage on both sides and distinguish clear from crossing a contact."""
    centers = []
    for i, center in enumerate(time):
        left, right = time.searchsorted([center - duration / 2, center + duration / 2])
        lo, hi = time.searchsorted([center - duration, center + duration])
        if min(left - lo, hi - right, (right - left) / 2) < 0.4 * duration / exposure:
            continue
        local = eclipse[left:right]
        if (at_edge and local.any() and not local.all()) or (not at_edge and not local.any()):
            centers.append(i)
    return np.asarray(centers, dtype=int)


def injection_profile(time, center, duration, exposure):
    """Trapezoid with 20% ingress/egress, integrated over each exposure."""
    offsets = ((np.arange(21) + 0.5) / 21 - 0.5) * exposure
    phase = abs(time[:, None] - center + offsets) / duration
    return np.clip((0.5 - phase) / 0.2, 0, 1).mean(axis=1)


def matches(events, center, duration):
    return [event for event in events if abs(event["t0"] - center) <= duration / 2]


def null_flux(frame, time, fit, rng):
    """Phase-locked eclipse residuals plus gap-aware, correlated out-of-eclipse noise."""
    flux = frame.flux.to_numpy()
    model = frame.binary_model.to_numpy()
    flat = frame.normalized_input.to_numpy()
    residual = flat - model
    ok = np.isfinite(residual)
    outside = ok & ~frame.eclipse_mask.to_numpy()
    scatter = 1.4826 * np.median(abs(residual[outside] - np.median(residual[outside])))
    cadence = np.median(np.diff(time))
    pairs = outside[1:] & outside[:-1] & (np.diff(time) < 1.5 * cadence)
    clipped = np.clip(residual, -4 * scatter, 4 * scatter)
    rho = np.clip(np.corrcoef(clipped[:-1][pairs], clipped[1:][pairs])[0, 1], -0.95, 0.95)
    if not np.isfinite(rho) or not scatter > 0:
        raise ValueError("Insufficient out-of-eclipse noise for a null simulation")
    # Preserve the median shape error on the observed binary phase grid.
    phase = ((time - fit["epoch_bjd"]) / fit["period_days"]) % 1
    bins = np.floor(phase * np.ceil(fit["period_days"] / cadence)).astype(int)
    shape_error = np.zeros(len(time))
    for b in np.unique(bins[ok & ~outside]):
        inside = (bins == b) & ok & ~outside
        shape_error[inside] = np.median(residual[inside])
    noise = rng.normal(0, scatter, len(time))
    gaps = np.r_[True, np.diff(time) >= 1.5 * cadence]
    for i in range(1, len(time)):
        if not gaps[i]:
            noise[i] = rho * noise[i - 1] + np.sqrt(1 - rho**2) * noise[i]
    out = flux.copy()
    out[ok] = (model[ok] + shape_error[ok] + noise[ok]) * flux[ok] / flat[ok]
    return out


def benchmark(path, seed, repeats, catalog=None):
    original, sources = read_curves([path], "hard", "pdcsap")
    base = original.copy()
    time = base.time.to_numpy()
    exposure = sources[0]["exposure_days"]
    rng = np.random.default_rng(seed)
    if catalog:
        prior = catalog_row(catalog, sources[0]["target"])
    else:
        auto_fit, _ = search(base, sources, {})
        prior = {k: auto_fit[k] for k in ("epoch_bjd", "period_days")}
    fit, sham = search(base, sources, prior)
    trials = []
    for hours, at_edge in product((3, 8), (False, True)):
        duration = hours / 24
        choices = eligible_centers(time, base.eclipse_mask.to_numpy(), duration, exposure, at_edge)
        if len(choices) < repeats:
            raise ValueError(f"Insufficient eligible windows for {hours} h, edge={at_edge}")
        # Pair depths at the same windows so comparisons across depth have equal coverage.
        centers = rng.choice(choices, size=repeats, replace=False)
        for depth, i in product((0.001, 0.003, 0.006), centers):
            trial = original.copy()
            profile = injection_profile(time, time[i], duration, exposure)
            for key in ("flux", "raw_flux"):
                trial[key] -= depth * np.median(original[key]) * profile
            _, events = search(trial, sources, prior)
            detected = matches(events, time[i], duration)
            old = matches(sham, time[i], duration)
            trials.append(
                dict(
                    center_bjd=time[i],
                    duration_hours=hours,
                    depth=depth,
                    edge=at_edge,
                    sham_match=bool(old),
                    matched=detected,
                    new_recovery=bool(detected) and not old,
                    residual_only_recovery=(
                        any(e["primary_pass"] == "residual" for e in detected)
                        and not any(e["primary_pass"] == "residual" for e in old)
                    ),
                    triggers=len(events),
                )
            )
    controls = []
    for _ in range(8):
        trial = original.copy()
        trial["flux"] = null_flux(base, time, fit, rng)
        # The synthetic control has one photometric stream.
        trial["raw_flux"] = trial.flux
        _, events = search(trial, sources, prior)
        controls.append(events)
    return dict(
        input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        sources=sources,
        prior=prior,
        fit=fit,
        seed=seed,
        repeats=repeats,
        sham_events=sham,
        trials=trials,
        null_events=controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits", type=Path)
    parser.add_argument("--eb-catalog", type=Path, help="Use this catalog row for every fit")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=80081)
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    result = benchmark(args.fits, args.seed, args.repeats, args.eb_catalog)
    args.out.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
