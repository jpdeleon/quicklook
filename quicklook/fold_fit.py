"""Physical transit fit to the phase-folded light curve, with b free.

TLS fits a single limb-darkened template of a near-central transit
(b = 0.32), stretched in time and scaled to the mean in-transit depth. A
grazing planet's V-shaped transit has no flat bottom, so the best template
is a box that is too long and too shallow (one TOI-1355 b run: 3.0 h and 2.7 ppt
against 2.1 h and 5.0 ppt). This module fits a circular, quadratic
limb-darkened model (TLS's own ``transit_model``, batman conventions) with
Rp/Rs, b, a/Rs, a mid-time shift and the baseline free, so the fold panel
can draw the shape the data actually have. TLS's numbers are left alone.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.optimize import least_squares
from transitleastsquares.transit_model import light_curve

LIMB_DARKENING = (0.4804, 0.1867)  # TLS's default quadratic coefficients
WINDOW_DURATIONS = 2.0  # fit |phase| < 2 x the TLS duration
N_BINS = 200  # phase bins across the window
MIN_POINTS = 50  # raw points needed in the window
MIN_BINS = 20
MIN_DELTA_CHI2 = 25.0  # vs a flat line: a ~5 sigma transit
MODEL_POINTS = 400
B_STARTS = (0.1, 0.5, 0.85, 0.95)  # grazing solutions need a start near b ~ 1


@dataclass(frozen=True)
class FoldFit:
    rp_rs: float
    b: float
    a_rs: float
    dt0: float  # days; mid-transit shift from the fold centre
    baseline: float
    depth: float  # fractional, deepest point of the model
    t14: float  # days
    chi2: float
    chi2_box: float  # same model with b fixed at 0 (a flat-bottomed transit)
    chi2_flat: float
    n_bins: int
    phase: np.ndarray  # days, model grid
    model: np.ndarray


def model_flux(phase, period, rp, b, a_rs, dt0=0.0, u=LIMB_DARKENING) -> np.ndarray:
    """Relative flux of a circular transit at folded ``phase`` (days)."""
    inc = float(np.degrees(np.arccos(np.clip(b / a_rs, 0.0, 1.0))))
    return light_curve(
        np.asarray(phase, dtype=float), dt0, period, rp, a_rs, inc, 0.0, 90.0, list(u), "quadratic"
    )


def _t14(period, rp, b, a_rs) -> float:
    """Total duration (days) of a circular orbit (Winn 2010, eq. 14)."""
    sin_i = np.sqrt(max(1 - (b / a_rs) ** 2, 0.0))
    chord = np.sqrt(max((1 + rp) ** 2 - b**2, 0.0))
    return float(period / np.pi * np.arcsin(min(chord / (a_rs * sin_i), 1.0)))


def _binned(phase, flux, flux_err, half_window):
    """Mean flux per phase bin, with an error from the scatter (or the input errors)."""
    edges = np.linspace(-half_window, half_window, N_BINS + 1)
    idx = np.digitize(phase, edges) - 1
    x, y, e = [], [], []
    for k in range(N_BINS):
        sel = idx == k
        n = int(sel.sum())
        if n < 2:
            continue
        scatter = np.std(flux[sel], ddof=1) / np.sqrt(n)
        propagated = np.sqrt(np.sum(flux_err[sel] ** 2)) / n
        x.append(np.mean(phase[sel]))
        y.append(np.mean(flux[sel]))
        e.append(scatter if n >= 5 and scatter > 0 else propagated)
    return np.array(x), np.array(y), np.array(e)


def _fit(x, y, e, period, duration, b_fixed=None):
    """Best least-squares solution over the b starts; theta = rp, b, log a, dt0, c0."""
    depth0 = max(1 - np.percentile(y, 5), 1e-5)
    rp0 = float(np.clip(np.sqrt(depth0), 2e-3, 0.4))
    shift = duration / 2
    best = None
    for b0 in (b_fixed,) if b_fixed is not None else B_STARTS:
        chord = np.sqrt(max((1 + rp0) ** 2 - b0**2, 1e-3))
        a0 = float(np.clip(period / (np.pi * duration) * chord, 1.6, 290))

        def residuals(theta):
            rp, b, log_a, dt0, c0 = theta
            b = b if b_fixed is None else b_fixed
            return (y - c0 * model_flux(x, period, rp, b, np.exp(log_a), dt0)) / e

        lo = [1e-3, 0.0, np.log(1.5), -shift, 0.98]
        hi = [0.5, 1.5, np.log(300.0), shift, 1.02]
        start = np.clip([rp0, b0, np.log(a0), 0.0, 1.0], lo, hi)
        if b_fixed is not None:  # keep b pinned: a degenerate interval least_squares accepts
            lo[1], hi[1] = b_fixed, b_fixed + 1e-9
        res = least_squares(residuals, start, bounds=(lo, hi), x_scale="jac")
        if best is None or res.cost < best.cost:
            best = res
    return best


def fit_folded_transit(phase, flux, flux_err, period: float, duration: float) -> Optional[FoldFit]:
    """Fit a physical transit to folded data; None if there is no clear transit.

    ``phase`` is in days from mid-transit (``LightCurve.fold`` with
    ``normalize_phase=False``); ``duration`` (days, e.g. TLS's) sets the
    window and the starting a/Rs.
    """
    phase, flux = np.asarray(phase, dtype=float), np.asarray(flux, dtype=float)
    err = np.full(phase.shape, np.nan) if flux_err is None else np.asarray(flux_err, dtype=float)
    if not (np.isfinite(period) and np.isfinite(duration) and duration > 0):
        return None
    half_window = WINDOW_DURATIONS * duration
    keep = np.isfinite(phase) & np.isfinite(flux) & (np.abs(phase) < half_window)
    if keep.sum() < MIN_POINTS:
        return None
    err = np.where(np.isfinite(err[keep]), err[keep], np.nanstd(flux[keep]))
    x, y, e = _binned(phase[keep], flux[keep], err, half_window)
    if x.size < MIN_BINS:
        return None
    free = _fit(x, y, e, period, duration)
    box = _fit(x, y, e, period, duration, b_fixed=0.0)
    chi2, chi2_box = 2 * free.cost, 2 * box.cost
    baseline = np.average(y, weights=e**-2)
    chi2_flat = float(np.sum(((y - baseline) / e) ** 2))
    if not free.success or chi2_flat - chi2 < MIN_DELTA_CHI2:
        return None
    rp, b, log_a, dt0, c0 = free.x
    a_rs = float(np.exp(log_a))
    grid = np.linspace(-half_window, half_window, MODEL_POINTS)
    curve = c0 * model_flux(grid, period, rp, b, a_rs, dt0)
    depth = float(1 - model_flux(np.array([dt0]), period, rp, b, a_rs, dt0)[0])
    return FoldFit(
        rp_rs=float(rp),
        b=float(b),
        a_rs=a_rs,
        dt0=float(dt0),
        baseline=float(c0),
        depth=depth,
        t14=_t14(period, rp, b, a_rs),
        chi2=float(chi2),
        chi2_box=float(chi2_box),
        chi2_flat=chi2_flat,
        n_bins=int(x.size),
        phase=grid,
        model=curve,
    )
