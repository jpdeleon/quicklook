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

GLS_OVERSAMPLING = 10
# Frequencies kept after reducing the oversampling (about 200 d of spot coherence).
GLS_MAX_FREQUENCIES = 20_000
# Points x frequencies above which the search is limited (about 30 s).
GLS_MAX_WORK = 1.0e9
GLS_BIN_STEPS_D = tuple(minutes / 1440 for minutes in (10, 20, 30, 60))


def _n_frequencies(span: float, pbeg: float, pend: float, ofac: float) -> float:
    return (1 / pbeg - 1 / pend) * span * ofac


def _bin_series(data: np.ndarray, width: float) -> np.ndarray:
    """Mean time and flux per ``width`` bin; errors become errors of the mean.

    Non-finite points are dropped (they would turn every power value into NaN).
    """
    good = np.isfinite(data).all(axis=0)
    t, flux = data[0][good], data[1][good]
    index = np.floor((t - t.min()) / width).astype(int)
    count = np.bincount(index)
    kept = count > 0
    n = count[kept]
    rows = [
        np.bincount(index, t)[kept] / n,
        np.bincount(index, flux)[kept] / n,
    ]
    if len(data) == 3:
        rows.append(np.sqrt(np.bincount(index, data[2][good] ** 2)[kept]) / n)
    return np.array(rows)


def limit_gls_cost(
    data: np.ndarray,
    pbeg: float,
    pend: float,
    ofac: float = GLS_OVERSAMPLING,
    *,
    max_frequencies: float = GLS_MAX_FREQUENCIES,
    max_work: float = GLS_MAX_WORK,
) -> tuple[np.ndarray, float]:
    """Return ``(data, ofac)`` to give ``Gls`` so the search fits ``max_work``.

    ``data`` rows are time, flux and optionally flux error. The input is returned
    as is when the full search is already within budget.
    """
    time = data[0]
    span = float(np.nanmax(time) - np.nanmin(time))
    if span <= 0 or pend <= pbeg:
        return data, ofac
    if data.shape[1] * _n_frequencies(span, pbeg, pend, ofac) <= max_work:
        return data, ofac

    per_unit_ofac = _n_frequencies(span, pbeg, pend, 1.0)
    ofac = max(1.0, min(ofac, max_frequencies / per_unit_ofac))
    n_frequencies = per_unit_ofac * ofac
    if data.shape[1] * n_frequencies <= max_work:
        return data, ofac

    cadence = float(np.median(np.diff(np.sort(time))))
    binned = data
    for width in GLS_BIN_STEPS_D:
        if cadence >= width:  # binning would not shrink the series
            continue
        binned = _bin_series(data, width)
        if binned.shape[1] * n_frequencies <= max_work:
            break
    return binned, ofac


__all__ = ["GLS_MAX_FREQUENCIES", "GLS_MAX_WORK", "GLS_OVERSAMPLING", "limit_gls_cost"]
