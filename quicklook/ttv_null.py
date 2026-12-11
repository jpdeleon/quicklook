"""Empirical null for the O-C test: off-phase controls and constant-period injections.

The chi-square p-value of the linear ephemeris trusts the per-transit timing
errors. On active stars those errors are too small, and windows that hold no
transit at all also reject a linear ephemeris (issue #105). This module times
the same light curve two more ways, with the real transit windows cut out:

* **off-phase controls**: the found period shifted by ``CONTROL_PHASES`` in
  phase, where there is no transit to time;
* **injections**: constant-period transits of the fitted depth and duration at
  random phases, which have no TTV by construction.

The real test statistic is compared with both. It also measures how the O-C
follows the local flux slope and the rotation phase, which spot-driven timing
shifts do (Holczer et al. 2015; Oshagh et al. 2013).

The timing method is passed in as a ``Timer`` so the same null serves the
trapezoid fits and the gp-joint fits.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional, Sequence

import numpy as np
from scipy import stats

from .ttv import TTV_PVALUE_MAX, TransitTime, trapezoid, ttv_statistics

# timer(time, flux, error, period, t0) -> fitted transit times; ``error`` may be None.
Timer = Callable[
    [np.ndarray, np.ndarray, Optional[np.ndarray], float, float], Sequence[TransitTime]
]

CONTROL_PHASES = (0.25, 0.5, 0.75)
DEFAULT_INJECTIONS = 20
SLOPE_PVALUE_MAX = 0.01  # O-C rank-correlated with the local flux slope below this
ROTATION_PVALUE_MAX = 0.01  # O-C follows the rotation phase below this
MIN_CORRELATION_POINTS = 5
_MIN_SLOPE_CADENCES = 10
_ROTATION_TERMS = 2  # cosine and sine of the rotation phase


@dataclass(frozen=True)
class NullResult:
    """Real test statistic against off-phase controls and injected constant periods.

    Statistics are ``null_statistic`` values (smaller is more significant); NaN
    where fewer than three transits were timed.
    """

    statistic: float
    control_phases: tuple[float, ...]
    control_statistics: tuple[float, ...]
    injection_statistics: tuple[float, ...]
    n_requested: int

    control_methods: tuple[str, ...] = ()

    @property
    def n_controls(self):
        return int(np.isfinite(self.control_statistics).sum())

    @property
    def status(self):
        return "tested" if self.n_controls or self.n_injections else "untested"

    def _valid_injections(self) -> np.ndarray:
        values = np.asarray(self.injection_statistics, dtype=float)
        return values[np.isfinite(values)]

    @property
    def n_injections(self) -> int:
        """Injections with at least three timed transits."""
        return int(self._valid_injections().size)

    @property
    def fap(self) -> float:
        """Empirical false-alarm probability, (1 + k) / (1 + n).

        k of the n usable injections are at least as significant as the real
        signal. The add-one rule keeps it above zero: with n injections the
        smallest possible value is 1 / (n + 1).
        """
        valid = self._valid_injections()
        if not valid.size or not np.isfinite(self.statistic):
            return np.nan
        return float((1 + np.sum(valid <= self.statistic)) / (1 + valid.size))

    @property
    def injection_reaches(self) -> Optional[bool]:
        """True if any injection is at least as significant; None without injections."""
        valid = self._valid_injections()
        if not valid.size or not np.isfinite(self.statistic):
            return None
        return bool(np.any(valid <= self.statistic))

    @property
    def control_fires(self) -> bool:
        """True if an off-phase control passes the detection threshold."""
        return any(np.isfinite(s) and s < TTV_PVALUE_MAX for s in self.control_statistics)


def null_statistic(times: Sequence[TransitTime]) -> float:
    """Larger of the plain and robust linear-ephemeris p-values; NaN below three transits.

    A detection needs both below ``TTV_PVALUE_MAX``, so this is the number the
    detection threshold is applied to.
    """
    s = ttv_statistics(times)
    if s.ephemeris is None:
        return np.nan
    return float(max(s.pvalue, s.pvalue_robust))


def _phase_distance(time, period, t0) -> np.ndarray:
    return np.abs((time - t0 + period / 2) % period - period / 2)


def injection_phases(n: int, period: float, min_separation: float, rng) -> np.ndarray:
    """``n`` phase offsets in (0, 1) at least ``min_separation`` days from phase 0."""
    low = min_separation / period
    if n <= 0 or low >= 0.5:
        return np.empty(0)
    return rng.uniform(low, 1 - low, n)


def _inject(time, flux, period, t0, duration, depth) -> np.ndarray:
    epochs = np.rint((time - t0) / period)
    return flux * (1 - depth * trapezoid(time, t0 + epochs * period, duration))


def empirical_null(
    time,
    flux,
    error,
    period: float,
    t0: float,
    duration: float,
    depth: float,
    delta: float,
    statistic: float,
    timer: Timer,
    n_injections: int = DEFAULT_INJECTIONS,
    rng=None,
    control_timer: Optional[Timer] = None,
) -> NullResult:
    """Time off-phase controls and constant-period injections with ``timer``.

    Cadences within ``delta + duration / 2`` of a predicted real transit (the
    real timing windows) are removed first, so neither the controls nor the
    injections see the real signal. Injected transits sit far enough from those
    gaps that a fit shifted by up to ``delta`` stays on data.
    """
    rng = np.random.default_rng() if rng is None else rng
    time, flux = np.asarray(time, float), np.asarray(flux, float)
    gap = delta + duration / 2
    keep = _phase_distance(time, period, t0) > gap
    t, f = time[keep], flux[keep]
    e = None if error is None else np.asarray(error, float)[keep]

    controls, methods = [], []
    for phase in CONTROL_PHASES:
        epoch = t0 + phase * period
        statistic_control = null_statistic(timer(t, f, e, period, epoch))
        method = "transit_fit"
        if not np.isfinite(statistic_control) and control_timer is not None:
            statistic_control = null_statistic(control_timer(t, f, e, period, epoch))
            method = "timing_score"
        controls.append(statistic_control)
        methods.append(method if np.isfinite(statistic_control) else "untested")
    injected = []
    for u in injection_phases(n_injections, period, gap + delta + duration, rng):
        t0_inj = t0 + u * period
        f_inj = _inject(t, f, period, t0_inj, duration, depth)
        injected.append(null_statistic(timer(t, f_inj, e, period, t0_inj)))
    return NullResult(
        float(statistic),
        CONTROL_PHASES,
        tuple(controls),
        tuple(injected),
        n_injections,
        tuple(methods),
    )


# --- nuisance diagnostics -----------------------------------------------------------


def local_slopes(time, flux, times, duration: float, half_window: float):
    """Out-of-transit slope and curvature of the flux around each fitted transit.

    A quadratic is fitted to the cadences within ``half_window`` of the
    mid-time, excluding +-one duration. Returns two arrays (per day, per day^2),
    NaN where fewer than ``_MIN_SLOPE_CADENCES`` cadences are left.
    """
    time, flux = np.asarray(time, float), np.asarray(flux, float)
    slope = np.full(len(times), np.nan)
    curvature = np.full(len(times), np.nan)
    for i, tt in enumerate(times):
        x = time - tt.tc
        sel = (np.abs(x) < half_window) & (np.abs(x) > duration) & np.isfinite(flux)
        if sel.sum() < _MIN_SLOPE_CADENCES:
            continue
        c2, c1, _ = np.polyfit(x[sel], flux[sel], 2)
        slope[i], curvature[i] = c1, 2 * c2
    return slope, curvature


def oc_rank_correlation(oc, x):
    """Spearman rho and p-value of O-C against ``x``; NaNs below five finite pairs."""
    oc, x = np.asarray(oc, float), np.asarray(x, float)
    ok = np.isfinite(oc) & np.isfinite(x)
    if ok.sum() < MIN_CORRELATION_POINTS:
        return np.nan, np.nan
    if not np.ptp(x[ok]) or not np.ptp(oc[ok]):
        return np.nan, np.nan
    rho, p = stats.spearmanr(oc[ok], x[ok])
    return float(rho), float(p)


def rotation_phase_pvalue(tcs, oc, err, prot: float) -> float:
    """F-test p-value for O-C following a sinusoid in the stellar rotation phase.

    Weighted fits of a constant and of constant + cos + sin of ``2 pi tc / prot``.
    The F ratio uses the scatter itself, so it holds when the quoted timing
    errors are too small. NaN below five transits or without a period.
    """
    tcs, oc, err = (np.asarray(a, float) for a in (tcs, oc, err))
    n = tcs.size
    if n < MIN_CORRELATION_POINTS or not (np.isfinite(prot) and prot > 0):
        return np.nan
    w = 1 / err**2
    angle = 2 * np.pi * tcs / prot
    design = np.column_stack([np.ones(n), np.cos(angle), np.sin(angle)])

    def chi2(columns):
        a = design[:, :columns]
        coef = np.linalg.lstsq(a * np.sqrt(w)[:, None], oc * np.sqrt(w), rcond=None)[0]
        return float(np.sum(w * (oc - a @ coef) ** 2))

    constant, full = chi2(1), chi2(1 + _ROTATION_TERMS)
    dof = n - 1 - _ROTATION_TERMS
    if full <= 0:
        return 0.0
    f_ratio = ((constant - full) / _ROTATION_TERMS) / (full / dof)
    return float(stats.f.sf(f_ratio, _ROTATION_TERMS, dof))
