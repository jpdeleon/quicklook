"""Calibrate the trapezoid-fit TTV test on injections in correlated noise (#42).

Injects trapezoid transits on a strict linear ephemeris (null) or with a
sinusoidal TTV into white + AR(1) noise (an ARIMA(1,0,0) red component;
Kalman et al. 2022 show white-noise fits understate errors in such noise)
and runs the per-transit pipeline: ``fit_transit_times`` -> ``red_noise_beta``
-> ``inflate_errors`` -> ``ttv_statistics``. For each depth it prints:

* the median per-transit S/N,
* the median O-C chi2/dof before and after the beta inflation (null),
* the false-alarm rate of the raw verdict (``ttv_detected_raw``) and after
  the S/N gate of the vetting step (median S/N >= ``TTV_DETECTION_SNR_MIN``),
* the recovery rate of the injected TTV, raw and after the gate.

At low S/N the mid-time distribution is far from Gaussian (Judkovsky, Ofir &
Aharonson 2023), so the raw p-value over-flags; the S/N gate is what keeps
``ttv_detected`` calibrated there.

Usage: uv run scripts/calibrate_ttv_pvalue.py [--n-null 200] [--n-ttv 60]
       uv run scripts/calibrate_ttv_pvalue.py --bootstrap-midtimes 256
"""

from __future__ import annotations

import argparse

import numpy as np

from quicklook.ttv_pipeline import TTV_DETECTION_SNR_MIN
from quicklook.ttv import (
    default_delta,
    fit_transit_time,
    fit_transit_times,
    inflate_errors,
    red_noise_beta,
    trapezoid,
    ttv_statistics,
)

CADENCE = 2 / 1440  # days
SPAN = 27.0  # one TESS sector
PERIOD, T0, DURATION = 2.5, 0.7, 0.1
WHITE, RED, PHI = 8e-4, 4e-4, 0.97  # AR(1) correlation time ~ 1.6 h at 2 min cadence
TTV_AMPLITUDE, TTV_PERIOD_EPOCHS = 0.015, 5.3  # days, epochs
DEPTHS = (1.0e-3, 1.5e-3, 3.0e-3)


def ar1(n: int, phi: float, sigma: float, rng) -> np.ndarray:
    """Stationary AR(1) series with marginal standard deviation ``sigma``."""
    innovations = rng.normal(0, sigma * np.sqrt(1 - phi**2), n)
    x = np.empty(n)
    x[0] = rng.normal(0, sigma)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + innovations[i]
    return x


def light_curve(seed: int, depth: float, ttv: bool):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, SPAN, CADENCE)
    f = 1 + rng.normal(0, WHITE, t.size) + ar1(t.size, PHI, RED, rng)
    n = int((t[-1] - T0) / PERIOD) + 1
    epochs = np.arange(n)
    shifts = TTV_AMPLITUDE * np.sin(2 * np.pi * epochs / TTV_PERIOD_EPOCHS) if ttv else 0 * epochs
    for k, s in zip(epochs, shifts):
        f -= depth * trapezoid(t, T0 + k * PERIOD + s, DURATION)
    return t, f


def run(seed: int, depth: float, ttv: bool):
    t, f = light_curve(seed, depth, ttv)
    delta = default_delta(PERIOD, DURATION)
    raw = fit_transit_times(t, f, PERIOD, T0, DURATION, delta)
    if len(raw) < 3:
        return None
    beta = red_noise_beta(t, f, PERIOD, T0, DURATION)
    inflated = inflate_errors(raw, beta)
    before, after = ttv_statistics(raw), ttv_statistics(inflated)
    snr = float(np.median([tt.snr for tt in raw]))
    raw_chi2 = before.ephemeris.chi2 / before.ephemeris.dof
    inflated_chi2 = after.ephemeris.chi2 / after.ephemeris.dof
    vetted = after.detected and snr >= TTV_DETECTION_SNR_MIN
    return raw_chi2, inflated_chi2, snr, after.detected, vetted


def bootstrap_midtimes(draws):
    """Refit each accepted epoch of two flagged injections with fresh correlated noise."""
    delta = default_delta(PERIOD, DURATION)
    print("seed epoch S/N accepted/draws   offset minutes (p2.5 p16 p50 p84 p97.5)   beta_err_min")
    for seed, depth, has_ttv in [(9, DEPTHS[0], False), (10_000, DEPTHS[-1], True)]:
        time, flux = light_curve(seed, depth, has_ttv)
        fits = fit_transit_times(time, flux, PERIOD, T0, DURATION, delta)
        beta = red_noise_beta(time, flux, PERIOD, T0, DURATION)
        if not ttv_statistics(inflate_errors(fits, beta)).detected:
            raise RuntimeError(f"Calibration fixture {seed} no longer flags a TTV")
        for fit in fits:
            prediction = T0 + fit.epoch * PERIOD
            # Half an orbit includes the entire fitting window and no adjacent transit.
            window = time[np.abs(time - prediction) < PERIOD / 2]
            model = 1 - fit.depth * trapezoid(window, fit.tc, fit.duration)
            rng = np.random.default_rng([seed, fit.epoch, 42])
            offsets = []
            for _ in range(draws):
                flux_draw = model + rng.normal(0, WHITE, window.size)
                flux_draw += ar1(window.size, PHI, RED, rng)
                refit = fit_transit_time(window, flux_draw, prediction, DURATION, delta)
                if refit is not None:
                    offsets.append((refit.tc - fit.tc) * 1440)
            quantiles = np.percentile(offsets, [2.5, 16, 50, 84, 97.5]) if offsets else [np.nan] * 5
            print(
                f"{seed} {fit.epoch:2d} {fit.snr:5.1f} {len(offsets):4d}/{draws}"
                + "".join(f" {q:7.2f}" for q in quantiles)
                + f"   {fit.tc_err * beta * 1440:6.2f}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--n-null", type=int, default=200)
    parser.add_argument("--n-ttv", type=int, default=60)
    parser.add_argument(
        "--bootstrap-midtimes",
        type=int,
        metavar="DRAWS",
        help="run only the per-epoch parametric bootstrap on two flagged injections",
    )
    args = parser.parse_args()
    if args.bootstrap_midtimes is not None:
        if args.bootstrap_midtimes < 1:
            parser.error("--bootstrap-midtimes requires a positive number of draws")
        bootstrap_midtimes(args.bootstrap_midtimes)
        return
    print("depth  S/N  chi2/dof raw->beta  false alarm raw->gated  TTV recovered raw->gated")
    for depth in DEPTHS:
        null = np.array([r for s in range(args.n_null) if (r := run(s, depth, False))])
        ttv = np.array([r for s in range(args.n_ttv) if (r := run(10_000 + s, depth, True))])
        print(
            f"{depth:.4f} {np.median(null[:, 2]):5.1f}"
            f"   {np.median(null[:, 0]):5.2f} -> {np.median(null[:, 1]):4.2f}"
            f"        {null[:, 3].mean():5.3f} -> {null[:, 4].mean():5.3f}"
            f"          {ttv[:, 3].mean():4.2f} -> {ttv[:, 4].mean():4.2f}"
        )


if __name__ == "__main__":
    main()
