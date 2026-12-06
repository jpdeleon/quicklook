"""False-alarm sanity checks for a batch of TTV searches (#42, step 6).

Compares the fraction of timed targets flagged with TTVs against the Kepler
TTV catalogue of Mazeh et al. (2013, ApJS 208, 16): of 1960 KOIs timed over
twelve quarters, 130 showed highly significant TTVs and 13 more had small,
short-period TTV modulations. One or a few TESS sectors are far less
sensitive than twelve Kepler quarters, so a batch rate well *above* Kepler's
points to false alarms rather than to TTVs; a rate at or below it is
expected. Mazeh et al. also find the TTV period correlated with the orbital
period and the TTV amplitude, so among detections the TTV amplitude should
not fall with orbital period; a negative rank correlation is a warning sign.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.stats import binomtest, spearmanr

KEPLER_N_TIMED = 1960
KEPLER_N_SIGNIFICANT = 130  # "highly significant TTVs"
KEPLER_N_SHORT_PERIOD = 13  # small-amplitude, short-period modulations
KEPLER_RATE = KEPLER_N_SIGNIFICANT / KEPLER_N_TIMED
KEPLER_RATE_ALL = (KEPLER_N_SIGNIFICANT + KEPLER_N_SHORT_PERIOD) / KEPLER_N_TIMED
MIN_TIMED_TRANSITS = 3
MIN_TREND_DETECTIONS = 5
RATE_ALPHA = 0.01  # one-sided binomial test level for "above Kepler"
RATE_ALPHA_MARGINAL = 0.05


@dataclass(frozen=True)
class TTVRecord:
    name: str
    n_timed: int
    detected: bool  # vetted verdict
    detected_raw: bool
    period: float
    amplitude: float  # days


@dataclass(frozen=True)
class RateComparison:
    n_timed: int
    n_detected: int
    n_detected_raw: int
    rate: float
    rate_ci: tuple[float, float]  # 95% Clopper-Pearson
    pvalue_above_kepler: float  # one-sided, against KEPLER_RATE_ALL
    excess: bool  # rate significantly above Kepler's at RATE_ALPHA
    trend_rho: float  # Spearman, orbital period vs TTV amplitude, detections only
    trend_pvalue: float


def record_from_results(name: str, res: dict) -> TTVRecord | None:
    """A record from one ``*_tls.h5`` result, or None if the TTV search did not run."""
    if not res.get("ttv_search"):
        return None
    raw = bool(res.get("ttv_detected_raw", res.get("ttv_detected", False)))
    return TTVRecord(
        name=name,
        n_timed=int(res.get("n_ttv_transits", 0) or 0),
        detected=bool(res.get("ttv_detected", False)),
        detected_raw=raw,
        period=float(res.get("ttv_period", np.nan)),
        amplitude=float(res.get("ttv_amplitude", np.nan)),
    )


def load_records(directory) -> list[TTVRecord]:
    """Every ``*_tls.h5`` under ``directory`` (iterative ``_tls_p<n>`` files skipped)."""
    from quicklook import h5io

    out = []
    for path in sorted(Path(directory).rglob("*_tls.h5")):
        rec = record_from_results(path.stem, h5io.load(path))
        if rec is not None:
            out.append(rec)
    return out


def compare_with_kepler(records) -> RateComparison:
    """Detection rate among targets with >= 3 timed transits, against Mazeh et al. (2013)."""
    timed = [r for r in records if r.n_timed >= MIN_TIMED_TRANSITS]
    n, k = len(timed), sum(r.detected for r in timed)
    if n == 0:
        raise ValueError("No target has >= 3 timed transits.")
    test = binomtest(k, n, KEPLER_RATE_ALL, alternative="greater")
    ci = binomtest(k, n).proportion_ci(confidence_level=0.95, method="exact")
    detections = [
        r for r in timed if r.detected and np.isfinite(r.period) and np.isfinite(r.amplitude)
    ]
    rho = pval = np.nan
    if len(detections) >= MIN_TREND_DETECTIONS:
        rho, pval = spearmanr([r.period for r in detections], [r.amplitude for r in detections])
    return RateComparison(
        n_timed=n,
        n_detected=k,
        n_detected_raw=sum(r.detected_raw for r in timed),
        rate=k / n,
        rate_ci=(float(ci.low), float(ci.high)),
        pvalue_above_kepler=float(test.pvalue),
        excess=bool(test.pvalue < RATE_ALPHA),
        trend_rho=float(rho),
        trend_pvalue=float(pval),
    )


def _rate_verdict(c: RateComparison) -> str:
    if c.excess:
        return "EXCESS: likely false alarms"
    if c.pvalue_above_kepler < RATE_ALPHA_MARGINAL:
        return "marginally above Kepler: inspect the detections"
    return "consistent with or below Kepler"


def format_comparison(c: RateComparison) -> str:
    lines = [
        f"Timed targets (>= {MIN_TIMED_TRANSITS} transits): {c.n_timed}",
        f"TTV detections: {c.n_detected} vetted ({c.n_detected_raw} raw)",
        f"Rate: {c.rate:.3f} (95% CI {c.rate_ci[0]:.3f}-{c.rate_ci[1]:.3f})",
        f"Kepler (Mazeh et al. 2013): {KEPLER_RATE:.3f} significant, "
        f"{KEPLER_RATE_ALL:.3f} including short-period modulations",
        f"P(rate this high | Kepler rate) = {c.pvalue_above_kepler:.3g} -> " + _rate_verdict(c),
    ]
    if np.isfinite(c.trend_rho):
        lines.append(
            f"Orbital period vs TTV amplitude (detections): Spearman rho = {c.trend_rho:.2f} "
            f"(p = {c.trend_pvalue:.2g})"
            + (
                "; amplitude falls with period, check detections"
                if c.trend_rho < 0 and c.trend_pvalue < 0.05
                else ""
            )
        )
    else:
        lines.append(f"Period-amplitude trend: fewer than {MIN_TREND_DETECTIONS} detections")
    return "\n".join(lines)
