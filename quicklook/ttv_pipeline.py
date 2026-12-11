"""TTV search glue for ``TessQuickLook`` (step 5 of #42; kept out of tql.py for size).

``TTVMixin`` expects the host to provide ``flat_lc``, ``tls_results``,
``verbose`` and ``ttv_search``, plus ``SingleEventMixin``'s state for chaining
single events. Two entry points:

* ``run_ttv_search`` right after TLS, from the TLS ephemeris, so the iterative
  re-search can mask transits at their fitted times (``primary_transit_mask``).
* ``run_ttv_from_chain`` after the single-event search, when TLS found nothing
  periodic but three or more single events line up within a tolerance.
"""

from __future__ import annotations

from pathlib import Path

from quicklook.output_files import save_figure
from typing import Any, Optional

import matplotlib.pyplot as pl
import numpy as np
from loguru import logger

from quicklook.plot_river import plot_river_figure
from quicklook.plot_ttv import plot_aligned_transits, plot_oc
from quicklook.plot_ttv_local import plot_transit_gallery, plot_ttv_diagnostics
from quicklook.ttv import (
    TTV_MIN_TRANSITS,
    CycleSolution,
    TransitTime,
    TTVStats,
    anomalous_epochs,
    chain_events,
    cycle_count_solutions,
    default_delta,
    fit_transit_times,
    fitted_signal_mask,
    inflate_errors,
    red_noise_beta,
    snr_threshold,
    ttv_mask,
    ttv_statistics,
)
from quicklook.qats import QATS_FIT_FRACTION, covered_epoch_count, qats
from quicklook.ttv_local import LocalTTVResult, run_local_ttv
from quicklook.ttv_null import (
    CONTROL_PHASES,
    ROTATION_PVALUE_MAX,
    SLOPE_PVALUE_MAX,
    NullResult,
    empirical_null,
    local_slopes,
    null_statistic,
    oc_rank_correlation,
    rotation_phase_pvalue,
)

MINUTES_PER_DAY = 1440.0
TTV_FIGURE_SUFFIX = "_ttv.png"
TTV_GALLERY_SUFFIX = "_ttv_transits.png"
RIVER_SUFFIX = "_river.png"
MIN_EPHEM_PERIOD = 0.3  # days; TFOP fills missing values with 0.1
TTV_PERIOD_MATCH_TOL = 0.01  # timed period vs catalogue period (relative)
ROTATION_ALIAS_TOL = 0.03  # same tolerance as tql's rotation_alias_risk
ROTATION_ALIAS_HARMONICS = (1, 2, 3, 1 / 2, 1 / 3)
# Median per-transit S/N below which a TTV detection is not trusted: fits to such shallow
# transits wander and their quoted errors undershoot the scatter 4-10x. In the 392-TOI
# batch 58 of 69 detections lie below it (TOI-2339.01 at 5.3, TOI-3970.01 at 4.3).
TTV_DETECTION_SNR_MIN = 10.0
NULL_SEED = 105  # fixed so a rerun of --ttv-null gives the same injections
SLOPE_WINDOW_DURATIONS = 2.5  # local-slope window beyond +-delta, as in the gp-joint fit
_TTV_SOURCE_LABELS = {
    "tls": "TLS",
    "chain": "chained single events",
    "custom": "custom ephemeris",
}
_TTV_ARRAY_FIELDS = {
    "ttv_epochs": "epoch",
    "ttv_tcs": "tc",
    "ttv_tc_errs": "tc_err",
    "ttv_durations": "duration",
    "ttv_depths": "depth",
    "ttv_snrs": "snr",
}


class TTVMixin:
    """Per-transit timing fits, O-C statistics and the TTV figure panels."""

    # Provided by the host class (TessQuickLook / SingleEventMixin).
    flat_lc: Any
    tls_results: Any
    verbose: bool

    ttv_times: tuple[TransitTime, ...] = ()
    ttv_qats: Optional[tuple] = None
    ttv_anomaly_snrs: np.ndarray = np.array([])
    ttv_anomalous_epochs: list = []
    ttv_spot_crossing: Optional[bool] = None
    ttv_unfitted_epochs: list = []
    ttv_stats: Optional[TTVStats] = None
    ttv_source: str = ""
    ttv_delta: float = np.nan
    ttv_snr_min: float = np.nan
    ttv_beta: float = 1.0
    ttv_period_match: Optional[bool] = None  # None: no catalogue period to compare
    ttv_rotation_alias: Optional[bool] = None  # None: no rotation period
    ttv_cycle_solutions: list = []
    _ttv_input_ephem: Optional[tuple] = None
    _ttv_lc: Optional[tuple] = None  # (time, flux) the times were fitted on
    ttv_local: Optional[LocalTTVResult] = None
    ttv_injections: int = 10
    ttv_null_injections: int = 0  # --ttv-null: injections for the empirical null; 0 = off
    ttv_fixed_shape: bool = False
    _ttv_fixed_depth: Optional[float] = None
    ttv_null: Optional[NullResult] = None
    ttv_oc_slope: tuple = (np.nan, np.nan)  # Spearman (rho, p) of O-C vs local flux slope
    ttv_oc_curvature: tuple = (np.nan, np.nan)
    ttv_oc_rotation_p: float = np.nan

    # --- search -------------------------------------------------------------

    def run_ttv_search(self):
        """Fit every transit of the user's ephemeris, else of a periodic TLS signal.

        Needs ``--ttv-search``. A ``--custom-ephem`` (not masked out with
        ``--mask-ephem``) is timed whatever TLS found: on young, spotted stars TLS
        locks onto the rotation period and would time starspots instead. Without
        one, the TLS detection must pass the same periodic test as the
        single-event search (SDE >= 7, >= 3 transits).
        """
        if not getattr(self, "ttv_search", False):
            return None
        custom = self._custom_ephemeris()
        if custom is not None:
            period, t0, duration = custom
            if self.verbose:
                logger.info(
                    f"TTV search: timing the custom ephemeris (P={period:.5f} d) "
                    f"instead of the TLS signal (P={float(self.tls_results['period']):.5f} d)."
                )
            time, flux = self.flat_lc.time.value, self.flat_lc.flux.value
            return self._fit_and_store(time, flux, period, t0, duration, "custom")
        if not self._tls_is_periodic():
            if self.verbose:
                logger.info("TTV search: TLS signal is not periodic; nothing to time.")
            self._store_ttv_results()
            return None
        res = self.tls_results
        time, flux = self.flat_lc.time.value, self.flat_lc.flux.value
        return self._fit_and_store(time, flux, res["period"], res["T0"], res["duration"], "tls")

    def _custom_ephemeris(self):
        """(period, t0, duration) in days from ``--custom-ephem``, else None.

        None when the ephemeris came from the catalogue, when ``--mask-ephem``
        removed those transits, or when the period or duration is unusable.
        """
        if getattr(self, "ephem_source", None) != "custom" or getattr(self, "mask_ephem", False):
            return None
        period = getattr(self, "toi_period", None)
        epoch = getattr(self, "toi_epoch", None)
        dur = getattr(self, "toi_dur", None)
        if period is None or epoch is None or dur is None:
            return None
        period, t0, duration = float(period[0]), float(epoch[0]), float(dur[0])
        if not (np.isfinite(period) and period >= MIN_EPHEM_PERIOD and np.isfinite(t0)):
            return None
        if not (np.isfinite(duration) and duration > 0):
            return None
        return period, t0, duration

    def run_ttv_from_chain(self):
        """Chain three or more single events into a TTV-tolerant ephemeris.

        Runs only when the TLS-based search found nothing to time. A chain
        that yields at least three fitted transits makes the target
        ``periodic`` (the period is the chain's, not TLS's).
        """
        if not getattr(self, "ttv_search", False) or self.ttv_stats is not None:
            return None
        if not getattr(self, "single_event_search", False) or self.single_event_result is None:
            return None
        chain = chain_events(self.unexplained_events)
        if chain is None:
            return None
        period, t0, members = chain
        duration = float(np.median([e.duration for e in members]))
        time, flux = self._se_light_curve()
        stats = self._fit_and_store(time, flux, period, t0, duration, "chain")
        if stats is not None and stats.n >= TTV_MIN_TRANSITS:
            self.event_class = "periodic"
            self.tls_results["event_class"] = "periodic"
        return stats

    def _fit_and_store(self, time, flux, period, t0, duration, source):
        period, t0, duration = float(period), float(t0), float(duration)
        self._ttv_input_ephem = (period, t0, duration)
        self.ttv_delta = default_delta(period, duration, getattr(self, "ttv_window", None))
        self.ttv_snr_min = snr_threshold(self.ttv_delta, duration)
        flat_time, flat_flux = time, flux
        if getattr(self, "flatten_method", None) == "gp-joint":
            from quicklook.ttv_gp import fit_gp_times, folded_depth

            lc = self.raw_lc
            self._ttv_fixed_depth = (
                folded_depth(time, flux, period, t0, duration, self._exposure_days())
                if self.ttv_fixed_shape
                else None
            )
            self.ttv_times, detrended = fit_gp_times(
                lc.time.value,
                lc.flux.value,
                lc.flux_err.value,
                period,
                t0,
                duration,
                self.ttv_delta,
                self._exposure_days(),
                fixed_depth=self._ttv_fixed_depth,
            )
            if detrended is not None:  # else plot the flattened curve passed in
                time, flux = detrended
            self.ttv_beta = 1.0  # the likelihood already includes correlated noise
        else:
            times = fit_transit_times(time, flux, period, t0, duration, self.ttv_delta)
            self.ttv_beta = red_noise_beta(time, flux, period, t0, duration)
            self.ttv_times = inflate_errors(times, self.ttv_beta)
        self.ttv_stats = ttv_statistics(self.ttv_times)
        self.ttv_source = source
        self.ttv_null = self._run_null(flat_time, flat_flux, period, t0, duration)
        self._measure_oc_slopes(duration)
        self._ttv_lc = (np.asarray(time), np.asarray(flux))
        self.ttv_qats = self._run_qats_fallback(time, flux, period, t0, duration)
        self.ttv_anomaly_snrs, self.ttv_anomalous_epochs = anomalous_epochs(
            time, flux, self.ttv_times
        )
        self.ttv_cycle_solutions = (
            cycle_count_solutions(self.ttv_times) if self.ttv_stats.n >= 2 else []
        )
        self._store_ttv_results()
        if self.verbose:
            self._log_ttv_results()
        return self.ttv_stats

    def _exposure_days(self):
        exposure = getattr(self, "exptime", None)
        return exposure / 86400 if exposure else None

    # --- empirical null (--ttv-null) -------------------------------------------------

    def _null_timer(self, time, flux, period, t0, duration, control_shape):
        """Return the timer, prepared arrays and optional off-phase score function.

        The timer repeats the real fit: gp-joint on the raw flux with the rotation
        covariance held fixed, otherwise trapezoid fits on the flattened flux with
        the errors inflated by the real fit's red-noise beta.
        """
        if getattr(self, "flatten_method", None) == "gp-joint":
            from quicklook.ttv_gp import make_gp_timer

            lc = self.raw_lc
            made = make_gp_timer(
                lc.time.value,
                lc.flux.value,
                lc.flux_err.value,
                period,
                t0,
                duration,
                self.ttv_delta,
                self._exposure_days(),
                fixed_depth=self._ttv_fixed_depth,
                control_shape=control_shape,
            )
            return (None, None, None) if made is None else made
        beta, delta = self.ttv_beta, self.ttv_delta

        def timer(t, f, e, p, t0_new):
            return inflate_errors(fit_transit_times(t, f, p, t0_new, duration, delta), beta)

        return timer, (np.asarray(time, float), np.asarray(flux, float), None), None

    def _run_null(self, time, flux, period, t0, duration) -> Optional[NullResult]:
        """Off-phase controls and constant-period injections for a raw detection.

        Runs with ``--ttv-null N`` (N injections) and only when the analytic
        test fired: on active stars that p-value is not calibrated (#105).
        """
        n = int(getattr(self, "ttv_null_injections", 0) or 0)
        if n <= 0 or self.ttv_stats is None or not self.ttv_stats.detected:
            return None
        depth = float(np.median([tt.depth for tt in self.ttv_times]))
        fitted_duration = float(np.median([tt.duration for tt in self.ttv_times]))
        timer, arrays, control = self._null_timer(
            time, flux, period, t0, duration, (fitted_duration, depth)
        )
        if timer is None:
            logger.warning("TTV null untested: no usable light curve.")
            return NullResult(
                null_statistic(self.ttv_times),
                CONTROL_PHASES,
                (np.nan,) * len(CONTROL_PHASES),
                (),
                n,
                ("untested",) * len(CONTROL_PHASES),
            )
        null = empirical_null(
            *arrays,
            period,
            t0,
            fitted_duration,
            depth,
            self.ttv_delta,
            null_statistic(self.ttv_times),
            timer,
            n_injections=n,
            control_timer=control,
            rng=np.random.default_rng(NULL_SEED),
        )
        if self.verbose or null.status == "untested":
            controls = ", ".join(f"{s:.2g}" for s in null.control_statistics)
            logger.info(
                f"TTV null {null.status}: empirical FAP {null.fap:.2g} from {null.n_injections}/{n} "
                f"injections; {null.n_controls}/{len(CONTROL_PHASES)} usable off-phase control p-values [{controls}]"
            )
        return null

    def _measure_oc_slopes(self, duration):
        """Rank correlation of the O-C with the raw flux slope and curvature at each transit."""
        self.ttv_oc_slope = self.ttv_oc_curvature = (np.nan, np.nan)
        self.ttv_local_slopes = np.full(len(self.ttv_times), np.nan)
        self.ttv_local_curvatures = self.ttv_local_slopes.copy()
        stats, lc = self.ttv_stats, getattr(self, "raw_lc", None)
        if stats is None or stats.ephemeris is None or lc is None:
            return
        time = np.asarray(lc.time.value, dtype=float)
        flux = np.asarray(lc.flux.value, dtype=float)
        flux = flux / np.nanmedian(flux)
        half = self.ttv_delta + SLOPE_WINDOW_DURATIONS * duration
        slope, curvature = local_slopes(time, flux, self.ttv_times, duration, half)
        self.ttv_local_slopes, self.ttv_local_curvatures = slope, curvature
        self.ttv_oc_slope = oc_rank_correlation(stats.oc, slope)
        self.ttv_oc_curvature = oc_rank_correlation(stats.oc, curvature)

    def _null_rejections(self) -> list:
        """Reasons to reject a raw detection from ``--ttv-null``; empty when it did not run."""
        null = self.ttv_null
        if null is None:
            return []
        reasons = []
        if null.status == "untested":
            reasons.append("empirical null untested: no usable controls or injections")
        if null.control_fires:
            reasons.append("an off-phase control also rejects a linear ephemeris")
        if null.injection_reaches:
            reasons.append(
                "an injected constant-period signal is as significant "
                f"(empirical FAP {null.fap:.2g})"
            )
        rho, p = self.ttv_oc_slope
        if np.isfinite(p) and p < SLOPE_PVALUE_MAX:
            reasons.append(f"O-C follows the local flux slope (rho {rho:+.2f}, p {p:.2g})")
        rot_p = self.ttv_oc_rotation_p
        if np.isfinite(rot_p) and rot_p < ROTATION_PVALUE_MAX:
            reasons.append(f"O-C follows the rotation phase (p {rot_p:.2g})")
        return reasons

    def _null_values(self) -> dict:
        null = self.ttv_null
        values = {
            "ttv_fixed_shape": self.ttv_fixed_shape,
            "ttv_local_slopes": getattr(self, "ttv_local_slopes", np.array([])),
            "ttv_local_curvatures": getattr(self, "ttv_local_curvatures", np.array([])),
            "ttv_null_status": "not_run" if null is None else null.status,
            "ttv_null_n_controls": 0 if null is None else null.n_controls,
            "ttv_null_ran": null is not None,
            "ttv_oc_slope_rho": float(self.ttv_oc_slope[0]),
            "ttv_oc_slope_p": float(self.ttv_oc_slope[1]),
            "ttv_oc_curvature_rho": float(self.ttv_oc_curvature[0]),
            "ttv_oc_curvature_p": float(self.ttv_oc_curvature[1]),
        }
        if null is None:
            return values
        values.update(
            ttv_null_statistic=float(null.statistic),
            ttv_null_fap=float(null.fap),
            ttv_null_n_injections=null.n_injections,
            ttv_null_n_requested=int(null.n_requested),
            ttv_null_injection_statistics=np.asarray(null.injection_statistics, dtype=float),
            ttv_null_injection_reaches=null.injection_reaches,
            ttv_null_control_phases=np.asarray(null.control_phases, dtype=float),
            ttv_null_control_statistics=np.asarray(null.control_statistics, dtype=float),
            ttv_null_control_fires=null.control_fires,
            ttv_null_control_methods=null.control_methods,
        )
        return values

    def _run_qats_fallback(self, time, flux, period, t0, duration):
        """QATS when per-transit fits time fewer than half of the covered transits.

        Shallow transits that cannot be fitted one by one still add up in a
        quasi-periodic search (Carter & Agol 2013). Spacings are allowed within
        ``period +- ttv_delta``. The QATS times have no individual errors, so
        they are reported (``qats_*``) but do not enter the O-C test.
        """
        n_covered = covered_epoch_count(time, period, t0, duration)
        if n_covered < TTV_MIN_TRANSITS or len(self.ttv_times) >= QATS_FIT_FRACTION * n_covered:
            return None
        result = qats(time, flux, duration, period - self.ttv_delta, period + self.ttv_delta)
        if result is None:
            return None
        epochs = np.round((result.times - t0) / period).astype(int)
        oc = result.times - (t0 + epochs * period)
        if self.verbose:
            logger.info(
                f"TTV search: {len(self.ttv_times)} of {n_covered} covered transits fitted; "
                f"QATS found {result.n_transits} (S/N {result.snr:.1f}), "
                f"O-C rms {np.std(oc) * MINUTES_PER_DAY:.1f} min"
            )
        return result, epochs, oc

    # --- vetting ---------------------------------------------------------------

    def _catalogue_periods(self) -> list:
        """Known periods (d): the loaded ephemeris plus every ExoFOP planet entry."""
        periods = []
        toi = getattr(self, "toi_period", None)
        if toi is not None:
            periods.append(toi[0])
        exofop = getattr(self, "exofop_data", None) or {}
        for entry in exofop.get("planet_parameters") or []:
            periods.append(entry.get("per") if isinstance(entry, dict) else None)
        out = []
        for p in periods:
            try:
                p = float(p)
            except (TypeError, ValueError):
                continue
            if np.isfinite(p) and p >= MIN_EPHEM_PERIOD:
                out.append(p)
        return out

    def _rotation_period(self):
        res = self.tls_results
        gls = res.get("Prot_gls") if hasattr(res, "get") else None
        prot = gls[0] if gls is not None else getattr(self, "Prot_ls", None)
        try:
            prot = float(prot)
        except (TypeError, ValueError):
            return None
        return prot if np.isfinite(prot) and prot > 0 else None

    def _ttv_snr_median(self) -> float | None:
        """Median S/N of the timed transits; None when none were timed."""
        snrs = [tt.snr for tt in self.ttv_times if np.isfinite(tt.snr)]
        return float(np.median(snrs)) if snrs else None

    def vet_ttv_detection(self) -> bool:
        """Final TTV verdict: raw detection, on a catalogue period, not rotation.

        Runs after the rotation period is known (from ``append_tls_results``).
        ``ttv_detected_raw`` keeps the statistical verdict; ``ttv_detected`` is
        False when the timed period matches no catalogue period (when there is
        one), aliases the stellar rotation period, or rests on transits whose median
        S/N is below ``TTV_DETECTION_SNR_MIN``.
        """
        stats = self.ttv_stats
        eph = getattr(stats, "ephemeris", None)
        raw = bool(stats.detected) if stats is not None else False
        period = eph.period if eph is not None else np.nan
        self.ttv_period_match = self.ttv_rotation_alias = None
        snr_median = self._ttv_snr_median()
        low_snr = None if snr_median is None else snr_median < TTV_DETECTION_SNR_MIN
        if np.isfinite(period):
            known = self._catalogue_periods()
            if known:
                self.ttv_period_match = any(
                    abs(period - p) <= TTV_PERIOD_MATCH_TOL * p for p in known
                )
            prot = self._rotation_period()
            if prot is not None:
                self.ttv_rotation_alias = any(
                    abs(period - n * prot) <= ROTATION_ALIAS_TOL * n * prot
                    for n in ROTATION_ALIAS_HARMONICS
                )
        tcs = np.array([t.tc for t in self.ttv_times])
        prot = self._rotation_period()
        phases = (tcs / prot) % 1 if prot is not None else np.full(len(tcs), np.nan)
        oc = getattr(stats, "oc", None)
        for name, values in (
            ("depth", [t.depth for t in self.ttv_times]),
            ("rotation_phase", phases),
        ):
            rho, p = (
                oc_rank_correlation(oc, values)
                if oc is not None and len(oc) == len(values)
                else (np.nan, np.nan)
            )
            self.tls_results[f"ttv_oc_{name}_rho"] = rho
            self.tls_results[f"ttv_oc_{name}_p"] = p
        self.tls_results["ttv_rotation_phases"] = phases
        self.ttv_spot_crossing = self._spot_crossing_drives_ttv() if raw else None
        self.ttv_oc_rotation_p = self._oc_rotation_pvalue()
        null_reasons = self._null_rejections() if raw else []
        vetted = (
            raw
            and self.ttv_period_match is not False
            and not self.ttv_rotation_alias
            and not low_snr
            and not self.ttv_spot_crossing
            and not null_reasons
        )
        for key, val in (
            ("ttv_detected_raw", raw),
            ("ttv_detected", vetted),
            ("ttv_period_match", self.ttv_period_match),
            ("ttv_rotation_alias", self.ttv_rotation_alias),
            ("ttv_low_snr", low_snr),
            ("ttv_snr_median", snr_median),
            ("ttv_spot_crossing", self.ttv_spot_crossing),
            ("ttv_oc_rotation_p", float(self.ttv_oc_rotation_p)),
        ):
            self.tls_results[key] = val
        if raw and not vetted:
            reasons = []
            if self.ttv_period_match is False:
                reasons.append("timed period matches no catalogue period")
            if self.ttv_rotation_alias:
                reasons.append("timed period aliases the rotation period")
            if self.ttv_spot_crossing:
                reasons.append(
                    "the signal rests on transits with in-transit anomalies "
                    f"(epochs {self.ttv_anomalous_epochs})"
                )
            if low_snr:
                reasons.append(
                    f"median per-transit S/N {snr_median:.1f} is below {TTV_DETECTION_SNR_MIN:g}"
                )
            reasons.extend(null_reasons)
            logger.info(f"TTV vetting: detection rejected ({'; '.join(reasons)}).")
        return vetted

    def _oc_rotation_pvalue(self) -> float:
        """F-test p-value of the O-C against the rotation phase; NaN without Prot or O-C."""
        stats, prot = self.ttv_stats, self._rotation_period()
        oc = getattr(stats, "oc", None)
        if oc is None or getattr(stats, "ephemeris", None) is None or prot is None:
            return np.nan
        tcs = np.array([tt.tc for tt in self.ttv_times], dtype=float)
        if tcs.size != len(oc):
            return np.nan
        return rotation_phase_pvalue(tcs, oc, stats.oc_err, prot)

    def _spot_crossing_drives_ttv(self) -> bool | None:
        """True if dropping transits with in-transit anomalies removes the TTV.

        Spot or facula crossings distort individual transits and drag their
        fitted mid-times (Baluev et al. 2022). None when no transit is
        anomalous, or too few would remain to test.
        """
        flagged = set(getattr(self, "ttv_anomalous_epochs", []) or [])
        if not flagged:
            return None
        rest = [tt for tt in self.ttv_times if tt.epoch not in flagged]
        if len({tt.epoch for tt in rest}) < TTV_MIN_TRANSITS:
            return None
        return not ttv_statistics(rest).detected

    @property
    def ttv_detected(self) -> bool:
        """Vetted verdict when vetting ran, else the statistical one."""
        res = self.tls_results
        if hasattr(res, "get") and res.get("ttv_detected_raw") is not None:
            return bool(res.get("ttv_detected"))
        return bool(self.ttv_stats is not None and self.ttv_stats.detected)

    # --- local-baseline diagnostics (byproduct figures) ---------------------

    def _diagnostic_ephemeris(self):
        """(period, t0, duration, source): timed TLS/chain ephemeris, else TOI/custom."""
        stats = self.ttv_stats
        if (
            stats is not None
            and stats.ephemeris is not None
            and stats.n >= TTV_MIN_TRANSITS
            and np.isfinite(stats.ephemeris.period)
            and np.isfinite(stats.ephemeris.t0)
        ):
            dur = float(np.median([tt.duration for tt in self.ttv_times]))
            return stats.ephemeris.period, stats.ephemeris.t0, dur, self.ttv_source
        period = getattr(self, "toi_period", None)
        epoch = getattr(self, "toi_epoch", None)
        dur = getattr(self, "toi_dur", None)
        if period is None or epoch is None or float(period[0]) < MIN_EPHEM_PERIOD:
            return None
        if getattr(self, "mask_ephem", False):  # those transits were cut from raw_lc
            return None
        duration = float(dur[0]) if dur is not None and float(dur[0]) * 24 > 0.5 else None
        source = "custom" if getattr(self, "ephem_source", None) == "custom" else "toi"
        return float(period[0]), float(epoch[0]), duration, source

    def run_ttv_diagnostics(self):
        """Local-baseline timing of every transit on the raw flux (``*_ttv.png``).

        Runs with ``--ttv-search``. Uses the timed TLS/chain ephemeris when the TTV
        search fitted >= 3 transits, otherwise the TOI (or ``--ephem``) ephemeris,
        so it still works when TLS locks onto stellar variability.
        """
        if not getattr(self, "ttv_search", False):
            return None
        ephem = self._diagnostic_ephemeris()
        if ephem is None:
            if self.verbose:
                logger.info("TTV diagnostics: no timed or TOI ephemeris; skipped.")
            return None
        period, t0, duration, source = ephem
        lc = self.raw_lc
        time = np.asarray(lc.time.value, dtype=float)
        flux = np.asarray(lc.flux.value, dtype=float)
        flux = flux / np.nanmedian(flux)
        self._ttv_raw = (time, flux)
        self.ttv_local = run_local_ttv(
            time, flux, period, t0, duration, source=source, n_injections=int(self.ttv_injections)
        )
        self._store_ttv_local()
        if self.verbose and self.ttv_local is not None:
            r = self.ttv_local
            visits = ", ".join(
                f"{v.fit.offset * MINUTES_PER_DAY:+.0f}+-{v.err * MINUTES_PER_DAY:.0f}"
                for v in r.usable_visits()
            )
            logger.info(
                f"TTV diagnostics ({source} ephemeris, P={period:.5f} d): duration "
                f"{r.duration * 24:.2f} h, {len(r.usable_singles())}/{len(r.singles)} transits "
                f"timed, visit-mean O-C [min]: {visits or 'none'}"
                + (f", p_linear={r.visit_pvalue:.2g}" if np.isfinite(r.visit_pvalue) else "")
            )
        return self.ttv_local

    def _store_ttv_local(self):
        r = self.ttv_local
        vals = {"ttv_local_source": "" if r is None else r.source}
        if r is not None:
            vs, ss = r.usable_visits(), r.singles
            vals.update(
                ttv_local_period=r.period,
                ttv_local_t0=r.t0,
                ttv_local_duration=r.duration,
                ttv_local_best_offset=r.best_common_offset,
                ttv_local_visit_epochs=np.array([np.mean(v.epochs) for v in vs], dtype=float),
                ttv_local_visit_oc=np.array([v.fit.offset for v in vs], dtype=float),
                ttv_local_visit_err=np.array([v.err for v in vs], dtype=float),
                ttv_local_visit_snr=np.array([v.fit.snr for v in vs], dtype=float),
                ttv_local_visit_chi2=r.visit_chi2,
                ttv_local_visit_pvalue=r.visit_pvalue,
                ttv_local_epochs=np.array([s.epoch for s in ss], dtype=float),
                ttv_local_oc=np.array([s.fit.offset for s in ss], dtype=float),
                ttv_local_err=np.array([s.err for s in ss], dtype=float),
                ttv_local_snr=np.array([s.fit.snr for s in ss], dtype=float),
                ttv_local_usable=np.array([s.fit.usable for s in ss], dtype=bool),
            )
        for key, val in vals.items():
            self.tls_results[key] = val

    def _save_river_figure(self, fp) -> list:
        """Write ``<fp>_river.png`` whenever a TTV ephemeris was timed."""
        if self._ttv_input_ephem is None or self._ttv_lc is None:
            return []
        period, t0, duration = self._ttv_input_ephem
        events = getattr(self, "single_event_result", None)
        event_t0s = [e.t0 for e in events.events] if events is not None else []
        fig = plot_river_figure(
            *self._ttv_lc,
            period,
            t0,
            duration,
            self.ttv_times,
            event_t0s,
            self.ttv_stats,
            getattr(self, "target_name", ""),
        )
        path = Path(str(fp) + RIVER_SUFFIX)
        save_figure(
            fig, path, overwrite=getattr(self, "overwrite", False), dpi=120, bbox_inches="tight"
        )
        pl.close(fig)
        logger.info(f"Saved: {path}")
        return [path]

    def _save_ttv_figures(self, fp) -> list:
        """Write the river diagram, plus ``<fp>_ttv.png`` and ``<fp>_ttv_transits.png``
        when the local diagnostics ran."""
        out = self._save_river_figure(fp)
        r = self.ttv_local
        if r is None:
            return out
        title = getattr(self, "target_name", "")
        for suffix, make in (
            (TTV_FIGURE_SUFFIX, lambda: plot_ttv_diagnostics(r, title)),
            (TTV_GALLERY_SUFFIX, lambda: plot_transit_gallery(r, *self._ttv_raw, title)),
        ):
            fig = make()
            path = Path(str(fp) + suffix)
            save_figure(
                fig, path, overwrite=getattr(self, "overwrite", False), dpi=120, bbox_inches="tight"
            )
            pl.close(fig)
            logger.info(f"Saved: {path}")
            out.append(path)
        return out

    # --- outputs ------------------------------------------------------------

    def _store_ttv_results(self):
        stats, eph = self.ttv_stats, getattr(self.ttv_stats, "ephemeris", None)
        alternatives = [s for s in self.ttv_cycle_solutions if any(s.shifts)]
        values = {
            "ttv_search": True,
            "ttv_source": self.ttv_source,
            "ttv_detected": bool(stats.detected) if stats else False,
            "ttv_amplitude": float(stats.amplitude) if stats else np.nan,
            "ttv_rms": float(stats.rms) if stats else np.nan,
            "ttv_pvalue": float(stats.pvalue) if stats else np.nan,
            "ttv_pvalue_robust": float(stats.pvalue_robust) if stats else np.nan,
            "n_ttv_transits": len(self.ttv_times),
            "ttv_period": eph.period if eph else np.nan,
            "ttv_t0": eph.t0 if eph else np.nan,
            "ttv_delta": float(self.ttv_delta),
            "ttv_snr_min": float(self.ttv_snr_min),
            "ttv_beta": float(self.ttv_beta),
            **self._qats_values(),
            **self._null_values(),
            "ttv_anomaly_snrs": np.asarray(self.ttv_anomaly_snrs, dtype=float),
            "ttv_n_anomalous": len(self.ttv_anomalous_epochs),
            "ttv_oc": np.asarray(stats.oc if stats else [], dtype=float),
            "ttv_n_cycle_solutions": len(self.ttv_cycle_solutions),
            "ttv_alt_periods": np.array([s.period for s in alternatives], dtype=float),
        }
        for key, attr in _TTV_ARRAY_FIELDS.items():
            values[key] = np.array([getattr(tt, attr) for tt in self.ttv_times], dtype=float)
        for key, val in values.items():
            self.tls_results[key] = val

    def _qats_values(self) -> dict:
        q = getattr(self, "ttv_qats", None)
        if q is None:
            return {"qats_ran": False}
        result, epochs, oc = q
        return {
            "qats_ran": True,
            "qats_snr": float(result.snr),
            "qats_n_transits": int(result.n_transits),
            "qats_times": np.asarray(result.times, dtype=float),
            "qats_epochs": np.asarray(epochs, dtype=int),
            "qats_oc": np.asarray(oc, dtype=float),
        }

    def _log_ttv_results(self):
        stats = self.ttv_stats
        msg = f"TTV search ({self.ttv_source}): {len(self.ttv_times)} transit(s) fitted"
        if stats is not None and stats.ephemeris is not None:
            msg += (
                f", P={stats.ephemeris.period:.5f} d, O-C amplitude "
                f"{stats.amplitude * MINUTES_PER_DAY:.1f} min, beta={self.ttv_beta:.2f}, "
                f"p={stats.pvalue:.2g} "
                f"(robust {stats.pvalue_robust:.2g}) -> "
                f"{'TTVs detected' if stats.detected else 'consistent with a linear ephemeris'}"
            )
        if len(self.ttv_cycle_solutions) > 1:
            periods = ", ".join(f"{s.period:.5f}" for s in self.ttv_cycle_solutions)
            msg += f"; cycle count ambiguous across gaps, P in {{{periods}}} d"
        logger.info(msg)

    # --- masking for the iterative search ------------------------------------

    def primary_transit_mask(self, lc, margin: float = 1.2) -> np.ndarray:
        """Mask the primary signal at its fitted times where available.

        Epochs whose fit failed but that have data in their timing window are
        masked over the whole ``+- ttv_delta`` window, so a displaced transit
        the fit missed does not stay in the light curve for the re-search.
        Their count is stored as ``ttv_n_unfitted``. Epochs without enough
        data for that keep the linear-ephemeris mask.
        """
        linear = self._transit_mask_for_lc(lc, self.tls_results, margin=margin)
        if not self.ttv_times or self.ttv_source != "tls":
            return linear
        time = np.asarray(lc.time.value, dtype=float)
        period, t0, duration = self._ttv_input_ephem
        mask, missing = fitted_signal_mask(
            time, period, t0, duration, self.ttv_times, self.ttv_delta, margin
        )
        self.ttv_unfitted_epochs = missing
        self.tls_results["ttv_n_unfitted"] = len(missing)
        self.tls_results["ttv_unfitted_epochs"] = np.asarray(missing, dtype=int)
        epochs = np.round((time - t0) / period).astype(int)
        fitted = [tt.epoch for tt in self.ttv_times]
        unfitted = ~np.isin(epochs, fitted)
        return mask | (linear & unfitted)

    def candidate_transit_mask(self, lc, results, margin: float = 1.2) -> np.ndarray:
        """Mask an iterative-search candidate, at fitted times when ``--ttv-search`` is on.

        Each new signal gets the same treatment as the primary: its transits
        are fitted one by one on ``lc`` and masked where they are, with the
        full timing window kept for epochs that could not be fitted (Li et
        al. 2019). The counts go into ``results`` as ``n_fitted_transits``
        and ``n_unfitted_transits``. Without ``--ttv-search``, or under the
        joint-GP flattening, the linear-ephemeris mask is used.
        """
        linear = self._transit_mask_for_lc(lc, results, margin=margin)
        if not getattr(self, "ttv_search", False):
            return linear
        if getattr(self, "flatten_method", None) == "gp-joint":
            return linear
        period = float(getattr(results, "period", np.nan))
        t0 = float(getattr(results, "T0", np.nan))
        duration = float(getattr(results, "duration", np.nan))
        if not all(np.isfinite(v) for v in (period, t0, duration)):
            return linear
        time = np.asarray(lc.time.value, dtype=float)
        flux = np.asarray(lc.flux.value, dtype=float)
        delta = default_delta(period, duration, getattr(self, "ttv_window", None))
        times = fit_transit_times(time, flux, period, t0, duration, delta)
        mask, missing = fitted_signal_mask(time, period, t0, duration, times, delta, margin)
        for key, val in (("n_fitted_transits", len(times)), ("n_unfitted_transits", len(missing))):
            try:
                results[key] = val
            except Exception:  # some TLS result objects are read-only
                setattr(results, key, val)
        if self.verbose:
            logger.info(
                f"Masking candidate P={period:.4f} d at {len(times)} fitted time(s); "
                f"{len(missing)} unfitted epoch(s) masked over +-{delta * 24:.1f} h"
            )
        epochs = np.round((time - t0) / period).astype(int)
        unfitted = ~np.isin(epochs, [tt.epoch for tt in times])
        return mask | (linear & unfitted)

    # --- figure ---------------------------------------------------------------

    @property
    def has_ttv_layout(self) -> bool:
        """TTV panels replace odd/even and secondary when >= 3 transits were fitted."""
        return (
            self.ttv_stats is not None
            and self.ttv_stats.n >= TTV_MIN_TRANSITS
            and getattr(self, "event_class", None) not in ("mono", "duo")
        )

    def ttv_transit_mask(self, lc, margin: float = 1.0) -> np.ndarray:
        """Cadences of ``lc`` inside the fitted transits (for panel 4)."""
        return ttv_mask(np.asarray(lc.time.value, dtype=float), self.ttv_times, margin=margin)

    def _plot_ttv_panels(self, axes):
        """Panel 7: transits aligned on their fitted times. Panel 8: O-C."""
        time, flux = self._ttv_lc
        plot_aligned_transits(time, flux, self.ttv_times, ax=axes[6])
        alternatives: list[CycleSolution] = [s for s in self.ttv_cycle_solutions if any(s.shifts)]
        verdict = {
            "detected": "TTVs detected",
            "rejected (vetting)": "TTVs rejected by vetting",
        }.get(self._ttv_verdict_label(), "linear ephemeris OK")
        plot_oc(self.ttv_stats, ax=axes[7], n_alternatives=len(alternatives), verdict=verdict)

    def _ttv_verdict_label(self) -> str:
        if self.ttv_detected:
            return "detected"
        if self.ttv_stats is not None and self.ttv_stats.detected:
            return "rejected (vetting)"
        return "not significant"

    def _ttv_candidate_rows(self) -> list:
        stats = self.ttv_stats
        eph = stats.ephemeris
        rows = [
            ("TTV source", _TTV_SOURCE_LABELS.get(self.ttv_source, self.ttv_source)),
            ("Mean period", f"{eph.period:.5f}" + r"$\pm$" + f"{eph.period_err:.5f} d"),
            ("Transits timed", f"{stats.n}"),
            ("TTV amplitude", f"{stats.amplitude * MINUTES_PER_DAY:.1f} min"),
            ("TTV p-value", f"{stats.pvalue:.2g} (robust {stats.pvalue_robust:.2g})"),
            ("TTVs", self._ttv_verdict_label()),
        ]
        if len(self.ttv_cycle_solutions) > 1:
            rows.append(("Cycle solutions", f"{len(self.ttv_cycle_solutions)}"))
        return rows


__all__ = ["TTVMixin"]
