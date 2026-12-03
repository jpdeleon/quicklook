"""Per-sector checks for the precession search.

A sector whose transit is missing, or whose mid-time is stuck at its bound,
carries no information about ``b``. A fit with ``b`` pinned at 0 does, but its
Jacobian does not: the model depends on ``b^2``, so the derivative vanishes and
the covariance reports a zero error. There the error comes from the likelihood.
"""

from __future__ import annotations

from typing import Callable

import numpy as np
from scipy.optimize import least_squares

MIN_B_ERR = 1e-6  # a smaller error is a degenerate covariance, not a measurement
MIN_DETECTION_DELTA_CHI2 = 25.0  # transit model against a flat line (5 sigma)
BOUND_FRACTION = 0.99  # |dt0| beyond this fraction of its bound is "at the bound"
PROFILE_STEPS = 20
CORRUPT_DEPTHS = 2.0  # times the deepest dip in any other window
CORRUPT_SIGMA = 5.0
MIN_SIDE_POINTS = 3
MEDIAN_ERR_FACTOR = 1.2533  # standard error of a median, in sigma / sqrt(n)  # bisection steps for the profile error


def detection_delta_chi2(flux: np.ndarray, flux_err: np.ndarray, chi2_model: float) -> float:
    """Chi^2 improvement of the transit model over a constant flux level."""
    weight = 1 / flux_err**2
    level = np.sum(weight * flux) / np.sum(weight)
    return float(np.sum(weight * (flux - level) ** 2) - chi2_model)


def sector_quality(
    b: float,
    rp_rs: float,
    rp_rs_err: float,
    delta_chi2: float,
    mid_offsets: np.ndarray,
    mid_bound: float,
) -> str:
    """Why a sector cannot constrain ``b``; empty if it can."""
    no_crossing = b >= 1 + rp_rs
    degenerate = not (np.isfinite(rp_rs_err) and rp_rs_err > 0)
    if no_crossing or degenerate or delta_chi2 < MIN_DETECTION_DELTA_CHI2:
        return "no_transit"
    if np.any(np.abs(mid_offsets) >= BOUND_FRACTION * mid_bound):
        return "mid_time_at_bound"
    return ""


def profile_b_error(
    residuals: Callable,
    b_best: float,
    nuisance: np.ndarray,
    bounds: tuple,
    b_max: float,
    delta_chi2: float,
) -> float:
    """Upward 68% error on ``b`` from the profile likelihood, ``inf`` if unbounded.

    ``residuals(nuisance, b)`` returns weighted residuals. ``nuisance`` is refitted
    at each trial ``b``; ``delta_chi2`` is the rise that defines one sigma.
    """

    def chi2(b: float) -> float:
        start = np.clip(nuisance, bounds[0], bounds[1])
        fit = least_squares(residuals, start, bounds=bounds, args=(b,), x_scale="jac")
        return float(2 * fit.cost)

    target = chi2(b_best) + delta_chi2
    if chi2(b_max) < target:
        return float("inf")
    low, high = b_best, b_max
    for _ in range(PROFILE_STEPS):
        middle = 0.5 * (low + high)
        low, high = (low, middle) if chi2(middle) >= target else (middle, high)
    return float(max(high - b_best, MIN_B_ERR))


def _deepest_bin(phase, flux, duration: float) -> float:
    """Lowest median flux in bins half a duration wide, wherever the transit is."""
    bins = np.floor(phase / (0.5 * duration)).astype(int)
    medians = [
        np.median(flux[bins == b])
        for b in np.unique(bins)
        if np.count_nonzero(bins == b) >= MIN_SIDE_POINTS
    ]
    return float(min(medians)) if medians else float(np.median(flux))


def corrupted_windows(windows, duration: float) -> tuple:
    """Flag transit windows with a baseline excursion no transit could cause.

    ``windows`` is a sequence of ``(phase, flux, level, scatter)``, one per
    transit, with ``phase`` in days from the expected mid-time. A window is
    flagged when, on either side more than one duration from mid-transit, the
    median is more than ``CORRUPT_DEPTHS`` times further from the level than the
    deepest dip of any other window. A mistimed transit is only as deep as the
    others, so large timing variations (which leave many windows empty) are safe.
    """
    depths = [level - _deepest_bin(phase, flux, duration) for phase, flux, level, _ in windows]
    if len(depths) < 2:
        return (False,) * len(depths)
    ranked = np.argsort(depths)[::-1]

    def is_corrupted(index, phase, flux, level, scatter) -> bool:
        depth = max(depths[ranked[1] if index == ranked[0] else ranked[0]], 0.0)
        for side in (phase < -duration, phase > duration):
            n = np.count_nonzero(side)
            if n < MIN_SIDE_POINTS:
                continue
            offset = abs(np.median(flux[side]) - level)
            noise = CORRUPT_SIGMA * MEDIAN_ERR_FACTOR * scatter / np.sqrt(n)
            if offset > max(CORRUPT_DEPTHS * depth, noise):
                return True
        return False

    return tuple(is_corrupted(i, *window) for i, window in enumerate(windows))
