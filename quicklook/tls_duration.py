"""Undo TLS's transit-duration bias on light curves with long gaps.

TLS (``transitleastsquares.stats.calculate_transit_duration_in_days``) turns
the best-fit width, a fraction of all cadences, into days as::

    width * (span / period) / n_epochs * fill_factor * period

where ``n_epochs`` counts *every* transit epoch across the baseline, including
the ones that fall in data gaps. The in-transit cadences only come from the
epochs that have data, so the duration is too short by
``n_with_data / n_epochs``. For one sector the two are about equal; for
stitched multi-year light curves they are not (TOI-270 c, 7 sectors over
7 yr: 34 of 470 epochs have data, so TLS reports 0.11 h for a 1.66 h
transit). Everything built on that duration then breaks, most visibly the
TTV search, whose per-transit window (+-1 duration) shrinks to +-7 min, so no
transit can be fitted.
"""

from __future__ import annotations

from importlib.metadata import version

import numpy as np
from packaging.version import Version

TLS_NEEDS_GAP_CORRECTION = Version(version("transitleastsquares")) < Version("2.0.2")
RAW_DURATION_KEY = "duration_tls_raw"


def gap_corrected_duration(duration, transit_count, distinct_transit_count) -> float:
    """TLS duration (days) rescaled from all epochs to the epochs with data.

    Returns ``duration`` unchanged when the counts are missing or unusable
    (the GPU backend reports neither), or when no epoch falls in a gap.
    """
    try:
        duration = float(duration)
        n_all = float(transit_count)
        n_data = float(distinct_transit_count)
    except (TypeError, ValueError):
        return duration
    if not all(np.isfinite(v) for v in (duration, n_all, n_data)):
        return duration
    if n_data <= 0 or n_all <= n_data:
        return duration
    return duration * n_all / n_data


def correct_tls_duration(results):
    """Replace ``results["duration"]`` with the gap-corrected value.

    TLS's own value is kept under ``duration_tls_raw``. Applying it twice is a
    no-op, and anything that is not a TLS results dict is returned untouched.
    Returns ``results`` for chaining.
    """
    if not isinstance(results, dict) or RAW_DURATION_KEY in results:
        return results
    raw = results.get("duration")
    results[RAW_DURATION_KEY] = raw
    if TLS_NEEDS_GAP_CORRECTION:
        results["duration"] = gap_corrected_duration(
            raw, results.get("transit_count"), results.get("distinct_transit_count")
        )
    return results
