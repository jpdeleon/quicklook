"""Refine a linear ephemeris from measured transit mid-time offsets.

TLS samples periods on a grid whose step, for a multi-year stitched light
curve, can exceed the period precision the data support: TOI-1355 b (five
sectors over 2 yr) sits between two grid points 1.35e-4 d apart, so folding
at the TLS period smears the transits by about +-13 min. Fitting the
per-sector (or per-transit) offsets from the TLS ephemeris with a straight
line in epoch recovers the period and T0 the timing actually supports.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np

MIN_TIMED_SECTORS = 3  # two points always lie on a line; three test it
MIN_EPOCH_SPAN = 1.0  # timed sectors must span at least one orbit


@dataclass(frozen=True)
class RefinedEphemeris:
    period: float
    period_err: float
    t0: float
    t0_err: float
    n_timed: int
    chi2_red: float


def refine_from_offsets(
    period: float,
    t0: float,
    t_mid,
    dt0,
    dt0_err,
    min_timed: int = MIN_TIMED_SECTORS,
) -> Optional[RefinedEphemeris]:
    """Weighted straight-line fit of ``dt0`` against epoch.

    ``dt0`` are mid-time offsets (days) from the ``(period, t0)`` ephemeris,
    measured around times ``t_mid``. Untimed entries (non-finite, or a
    non-positive error) are ignored. A period error ``dP`` shifts transit
    ``n`` by ``n * dP``, so ``dt0 = dT0 + n * dP``. Returns None when fewer
    than ``min_timed`` entries are timed or they do not span an orbit.
    Uncertainties are scaled up by ``sqrt(chi2_red)`` when the scatter
    exceeds the errors.
    """
    t_mid, dt0, err = (np.asarray(v, dtype=float) for v in (t_mid, dt0, dt0_err))
    timed = np.isfinite(t_mid) & np.isfinite(dt0) & np.isfinite(err) & (err > 0)
    if timed.sum() < min_timed:
        return None
    epoch = (t_mid[timed] - t0) / period
    if np.ptp(epoch) < MIN_EPOCH_SPAN:
        return None
    y, sigma = dt0[timed], err[timed]
    design = np.column_stack([np.ones_like(epoch), epoch])
    weighted = design / sigma[:, None]
    coeffs, *_ = np.linalg.lstsq(weighted, y / sigma, rcond=None)
    cov = np.linalg.inv(weighted.T @ weighted)
    dof = y.size - design.shape[1]
    chi2_red = float(np.sum(((y - design @ coeffs) / sigma) ** 2) / dof) if dof > 0 else np.nan
    if np.isfinite(chi2_red) and chi2_red > 1:
        cov = cov * chi2_red
    d_t0, d_period = coeffs
    return RefinedEphemeris(
        period=float(period + d_period),
        period_err=float(np.sqrt(cov[1, 1])),
        t0=float(t0 + d_t0),
        t0_err=float(np.sqrt(cov[0, 0])),
        n_timed=int(y.size),
        chi2_red=chi2_red,
    )
