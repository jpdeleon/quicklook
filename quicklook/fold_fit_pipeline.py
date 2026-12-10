"""Fit a physical transit (b free) to the fold, for the figure's fold panel.

Runs after the TLS search (and any ephemeris refinement) on ``fold_lc``.
The result only changes what the fold panel draws and adds ``fold_fit_*``
keys; TLS's period, duration and depth are kept as the search reported them.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from loguru import logger

from quicklook.fold_fit import FoldFit, fit_folded_transit


class FoldFitMixin:
    """Mixed into TessQuickLook; needs ``fold_lc`` and ``tls_results``."""

    fold_fit: Optional[FoldFit] = None

    def run_fold_fit(self) -> Optional[FoldFit]:
        """Fit the folded transit; None without a periodic TLS signal or a clear dip."""
        self.fold_fit = None
        if not self._tls_is_periodic() or getattr(self, "fold_lc", None) is None:
            return None
        res = self.tls_results
        lc = self.fold_lc
        flux_err = None if lc.flux_err is None else np.asarray(lc.flux_err.value, dtype=float)
        try:
            fit = fit_folded_transit(
                lc.time.value,
                np.asarray(lc.flux.value, dtype=float),
                flux_err,
                float(res["period"]),
                float(res["duration"]),
            )
        except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
            logger.warning(f"Fold fit failed ({exc}); the fold panel keeps the TLS model.")
            return None
        if fit is None:
            return None
        self.fold_fit = fit
        res.update(
            {
                "fold_fit_rp_rs": fit.rp_rs,
                "fold_fit_b": fit.b,
                "fold_fit_a_rs": fit.a_rs,
                "fold_fit_t14": fit.t14,
                "fold_fit_depth": fit.depth,
                "fold_fit_delta_chi2_box": fit.chi2_box - fit.chi2,
            }
        )
        if self.verbose:
            logger.info(
                f"Fold fit: b = {fit.b:.2f}, Rp/Rs = {fit.rp_rs:.3f}, "
                f"T14 = {fit.t14 * 24:.2f} h, depth = {fit.depth * 1e3:.2f} ppt "
                f"(TLS: {float(res['duration']) * 24:.2f} h)"
            )
        return fit

    def _fold_fit_summary_rows(self) -> list:
        """Candidate-properties rows for the figure, empty without a fit.

        Short rows: the value column is half the figure width.
        """
        fit = self.fold_fit
        if fit is None:
            return []
        return [
            ("b (fit)", f"{fit.b:.2f}"),
            ("Duration (fit)", f"{fit.t14 * 24:.2f} hr"),
            ("Depth (fit)", f"{fit.depth * 1e3:.2f} ppt"),
        ]
