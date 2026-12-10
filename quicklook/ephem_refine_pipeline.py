"""Refine the TLS ephemeris from the TDV search's per-sector mid-times.

Runs after ``run_tdv_search`` when it searched the TLS ephemeris (not a
custom one) in planet mode. A straight-line fit of the sector offsets gives
the period and T0 (``quicklook.ephem_refine``); TLS is then rerun over a
narrow, finely sampled window around that period so the transit model,
duration and depth match the sharper fold. The search periodogram and SDE
are kept from the original run; the original period, T0, duration and depth
are kept under ``*_tls`` keys.
"""

from __future__ import annotations

import copy
import math
from typing import Optional

import numpy as np
from loguru import logger

from quicklook.ephem_refine import RefinedEphemeris, refine_from_offsets

# Keys describing the period search itself, kept from the full-range TLS run:
# over the narrow refinement window they would be meaningless.
SEARCH_KEYS = (
    "SDE",
    "SDE_raw",
    "FAP",
    "periods",
    "power",
    "power_raw",
    "SR",
    "chi2",
    "chi2red",
    "chi2_min",
    "chi2red_min",
)
ORIGINAL_KEYS = ("period", "T0", "duration", "depth")  # saved as <key>_tls
WINDOW_SIGMA = 5.0  # rerun window: +-5 sigma of the fitted period
MIN_HALF_WINDOW = 5e-6  # days; floor for very precise fits
GRID_POINTS = 50  # TLS periods across the window
DEFAULT_OVERSAMPLING = 3  # TLS's own default


def _oversampling_for(period, half_window, time_span, r_star=1.0, m_star=1.0) -> int:
    """TLS oversampling factor that puts ~GRID_POINTS periods in the window.

    TLS's grid step scales as 1 / oversampling, so measure the step at
    oversampling 1 around ``period`` and scale it to the window.
    """
    from transitleastsquares import period_grid

    grid = np.sort(
        period_grid(
            R_star=r_star,
            M_star=m_star,
            time_span=time_span,
            period_min=period * 0.99,
            period_max=period * 1.01,
            oversampling_factor=1,
        )
    )
    if grid.size < 2:
        return DEFAULT_OVERSAMPLING
    step = float(np.median(np.diff(grid)))
    wanted = 2 * half_window / GRID_POINTS
    return max(DEFAULT_OVERSAMPLING, math.ceil(step / wanted))


class EphemRefineMixin:
    """Mixed into TessQuickLook; needs the TDV mixin and the TLS helpers."""

    ephem_refinement: Optional[RefinedEphemeris] = None

    def refine_ephemeris_from_tdv(self) -> Optional[RefinedEphemeris]:
        """Replace the TLS period and T0 with a fit to the TDV mid-times.

        Returns the refinement, or None when it does not apply: no TDV
        result, an EB or custom-ephemeris search, or too few timed sectors.
        """
        refined = self._fit_tdv_offsets()
        if refined is None:
            return None
        rerun = self._narrow_tls_rerun(refined)
        self.tls_results = self._merge_refined(refined, rerun)
        self.ephem_refinement = refined
        self._fold_at_tls_ephemeris()
        self.compute_advanced_vetting_metrics()  # secondary depth etc. use the fold
        return refined

    def _fit_tdv_offsets(self) -> Optional[RefinedEphemeris]:
        result = getattr(self, "tdv_result", None)
        ephem = getattr(self, "_tdv_ephem", None)
        res = self.tls_results
        if result is None or ephem is None or res is None or not result.sector_fits:
            return None
        if getattr(result, "models", None) is None or not hasattr(result.sector_fits[0], "dt0"):
            return None  # the EB branch, or a search that never fitted
        period, t0 = float(res["period"]), float(res["T0"])
        if (float(ephem[0]), float(ephem[1])) != (period, t0):
            return None  # TDV timed a custom ephemeris, not the TLS one (copied exactly)
        fits = result.sector_fits
        refined = refine_from_offsets(
            period,
            t0,
            [f.t_mid for f in fits],
            [np.nan if f.quality else f.dt0 for f in fits],
            [f.dt0_err for f in fits],
        )
        if refined is not None:
            shift_min = (refined.period - period) * 1440 * np.ptp([f.t_mid for f in fits]) / period
            logger.info(
                f"Ephemeris refined from {refined.n_timed} TDV sector mid-times: "
                f"P = {refined.period:.6f} +- {refined.period_err:.1e} d "
                f"(TLS grid {period:.6f} d; {shift_min:+.1f} min across the baseline), "
                f"T0 = {refined.t0:.5f} +- {refined.t0_err:.5f}"
            )
        return refined

    def _narrow_tls_rerun(self, refined: RefinedEphemeris):
        half = max(WINDOW_SIGMA * refined.period_err, MIN_HALF_WINDOW)
        lo, hi = refined.period - half, refined.period + half
        priors = self._tls_power_kwargs(lo, hi) if hasattr(self, "_tls_power_kwargs") else {}
        time = np.asarray(self.flat_lc.time.value, dtype=float)
        oversampling = _oversampling_for(
            refined.period,
            half,
            float(np.ptp(time)),
            priors.get("R_star", 1.0),
            priors.get("M_star", 1.0),
        )
        return self._tls_search(self.flat_lc, lo, hi, oversampling_factor=oversampling)

    def _merge_refined(self, refined: RefinedEphemeris, rerun):
        original = self.tls_results
        # copy.copy, not type(original)(original): TLS's results class reads a
        # positional argument as values in RESULT_KEYS order, not as a mapping.
        merged = copy.copy(original)
        merged.update({k: v for k, v in dict(rerun).items() if k not in SEARCH_KEYS})
        merged.update({f"{k}_tls": original[k] for k in ORIGINAL_KEYS if k in original})
        merged.update(
            {
                "period": refined.period,
                "period_uncertainty": refined.period_err,
                "T0": refined.t0,
                "T0_uncertainty": refined.t0_err,
                "ephem_refined": True,
                "ephem_refine_n_sectors": refined.n_timed,
            }
        )
        return merged
