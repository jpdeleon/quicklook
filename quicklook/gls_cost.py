"""Keep the rotation GLS affordable on multi-year baselines.

The GLS evaluates ``cos``/``sin`` for every point at every frequency, and its grid
has ``ofac * baseline * (1/Pbeg - 1/Pend)`` frequencies. Over 0.1 d to ~0.98 x
baseline that is ~100 x baseline frequencies: 200k of them for a 5 year
``--sector all`` target, times 490k cadences, was about an hour per periodogram.

Searches within budget are returned unchanged. Past it, the oversampling is
reduced first (spot patterns do not stay coherent for years, so a grid finer than
1/200 d is wasted), then the series is binned (a rotation signal is hours or
longer, 10-60 min bins keep it).
"""

from __future__ import annotations

import numpy as np
from loguru import logger

from quicklook.gls_prep import GLS_DEFAULT_OFAC, bin_for_gls, capped_oversampling

GLS_OVERSAMPLING = GLS_DEFAULT_OFAC
# Frequencies kept after reducing the oversampling (about 200 d of spot coherence).
GLS_MAX_FREQUENCIES = 20_000
# Points x frequencies above which the search is limited (about 30 s).
GLS_MAX_WORK = 1.0e9
GLS_BIN_STEPS_D = tuple(minutes / 1440 for minutes in (10, 20, 30, 60))


def _n_frequencies(span: float, pbeg: float, pend: float, ofac: float) -> float:
    return (1 / pbeg - 1 / pend) * span * ofac


def limit_gls_cost(
    data: np.ndarray,
    pbeg: float,
    pend: float,
    ofac: float = GLS_OVERSAMPLING,
    *,
    max_frequencies: float = GLS_MAX_FREQUENCIES,
    max_work: float = GLS_MAX_WORK,
) -> tuple[np.ndarray, float]:
    """Return ``(data, ofac)`` to give ``Gls`` for the target work budget.

    ``data`` rows are time, flux and optionally flux error. The input is returned
    as is when the full search is already within budget.
    """
    good = np.isfinite(data[:2]).all(axis=0)
    if len(data) == 3:
        valid_error = np.isfinite(data[2]) & (data[2] > 0)
        if np.any(good & valid_error):
            good &= valid_error
        else:
            data = data[:2]
    if not np.all(good):
        data = data[:, good]
    if data.shape[1] < 2:
        return data, ofac
    time = data[0]
    span = float(np.nanmax(time) - np.nanmin(time))
    if span <= 0 or pend <= pbeg:
        return data, ofac
    if data.shape[1] * _n_frequencies(span, pbeg, pend, ofac) <= max_work:
        return data, ofac

    per_unit_ofac = _n_frequencies(span, pbeg, pend, 1.0)
    ofac = capped_oversampling(pbeg, pend, span, ofac, max_frequencies)
    n_frequencies = per_unit_ofac * ofac
    if data.shape[1] * n_frequencies <= max_work:
        return data, ofac

    binned = data
    for width in GLS_BIN_STEPS_D:
        time_bin, flux_bin, error_bin = bin_for_gls(*data, width=width)
        rows = [time_bin, flux_bin] if error_bin is None else [time_bin, flux_bin, error_bin]
        binned = np.array(rows)
        if binned.shape[1] * n_frequencies <= max_work:
            break
    work = binned.shape[1] * n_frequencies
    if work > max_work:
        logger.warning(
            f"GLS needs about {work:.3g} point-frequency evaluations (budget {max_work:.3g}) "
            "after frequency reduction and binning up to 60 minutes."
        )
    return binned, ofac


__all__ = ["GLS_MAX_FREQUENCIES", "GLS_MAX_WORK", "GLS_OVERSAMPLING", "limit_gls_cost"]
