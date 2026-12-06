"""Quasi-periodic automated transit search (QATS; Carter & Agol 2013, ApJ 765, 132).

Per-transit fits (``quicklook.ttv``) need every transit to stand out on its
own. QATS instead finds the sequence of transit times, each spaced from the
previous by between ``spacing_min`` and ``spacing_max``, that maximises the
total box signal. Individually weak transits then add up while each is free to
shift within the allowed spacing, so it recovers TTV-perturbed transits too
shallow to time one by one.

The light curve is put on a uniform grid of step ``duration / GRID_PER_DURATION``;
a box of the transit width gives a depth S/N contribution ``d[n]`` per grid
point (zero where there is no data). For a fixed number of transits ``M`` the
best sequence comes from the recursion

    gamma_m[n] = d[n] + max(gamma_{m-1}[n - spacing_max .. n - spacing_min])

with the first transit within ``spacing_max`` of the start and the last within
``spacing_max`` of the end (Carter & Agol 2013, eqs. 7-9). Sequences with
different ``M`` are compared by ``S_M / sqrt(M)``, the detection S/N of a
box of total width ``M`` durations.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GRID_PER_DURATION = 8  # grid steps per transit duration
SPACING_FRACTION = 0.1  # default allowed spacing: period x (1 +- this)
QATS_FIT_FRACTION = 0.5  # run QATS when fewer than this fraction of covered transits fit


@dataclass(frozen=True)
class QATSResult:
    times: np.ndarray  # transit mid-times (days)
    snr: float  # S_M / sqrt(M)
    n_transits: int
    spacing: tuple[float, float]  # allowed spacing (days)


def _grid_signal(time, flux, duration):
    """Box depth S/N per grid point on a uniform grid; 0 where there is no data."""
    t, f = np.asarray(time, dtype=float), np.asarray(flux, dtype=float)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    step = duration / GRID_PER_DURATION
    if t.size < 2 or np.ptp(t) < duration:
        return None
    order = np.argsort(t)
    t, f = t[order], f[order]
    baseline = np.median(f)
    if not np.isfinite(baseline) or baseline <= 0:
        return None
    f = f / baseline
    edges = np.arange(t.min(), t.max() + step, step)
    idx = np.clip(np.digitize(t, edges) - 1, 0, edges.size - 2)
    n_bins = edges.size - 1
    counts = np.bincount(idx, minlength=n_bins).astype(float)
    sums = np.bincount(idx, weights=1.0 - f, minlength=n_bins)
    # Box of one duration: GRID_PER_DURATION grid steps.
    kernel = np.ones(GRID_PER_DURATION)
    box_sum = np.convolve(sums, kernel, mode="same")
    box_n = np.convolve(counts, kernel, mode="same")
    d = np.diff(f)
    sigma = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)
    if not np.isfinite(sigma) or sigma <= 0:
        return None
    with np.errstate(invalid="ignore", divide="ignore"):
        depth = np.where(box_n > 0, box_sum / box_n, 0.0)
        snr = np.where(box_n > 0, depth * np.sqrt(box_n) / sigma, 0.0)
    centres = (edges[:-1] + edges[1:]) / 2
    return centres, snr, step, box_n > 0


def _window_argmax(prev, s_min, s_max):
    """For each j: index and value of max(prev[j - s_max .. j - s_min]) (-inf if empty)."""
    n, width = prev.size, s_max - s_min + 1
    padded = np.concatenate([np.full(s_max, -np.inf), prev])
    # Window for j starts at padded index j (= prev index j - s_max).
    windows = np.lib.stride_tricks.sliding_window_view(padded, width)[:n]
    rel = np.argmax(windows, axis=1)
    best = windows[np.arange(n), rel]
    return rel + np.arange(n) - s_max, best


def _best_sequence(d, m, s_min, s_max):
    """Maximum total of ``d`` over ``m`` indices with spacings in [s_min, s_max].

    The first index is below ``s_max`` and the last within ``s_max`` of the end.
    """
    n = d.size
    gamma = np.full(n, -np.inf)
    gamma[: min(s_max, n)] = d[: min(s_max, n)]
    back = np.zeros((m, n), dtype=int)
    for k in range(1, m):
        arg, best = _window_argmax(gamma, s_min, s_max)
        back[k] = arg
        gamma = best + d
    tail_start = max(n - s_max, 0)
    tail = gamma[tail_start:]
    if not np.isfinite(tail).any():
        return -np.inf, []
    j = tail_start + int(np.argmax(tail))
    total = float(gamma[j])
    path = [j]
    for k in range(m - 1, 0, -1):
        j = int(back[k, j])
        path.append(j)
    return total, path[::-1]


def qats(time, flux, duration, spacing_min, spacing_max) -> QATSResult | None:
    """Best quasi-periodic sequence of transits with spacings in [spacing_min, spacing_max]."""
    if not (duration > 0 and 0 < spacing_min <= spacing_max):
        raise ValueError("Need duration > 0 and 0 < spacing_min <= spacing_max.")
    grid = _grid_signal(time, flux, duration)
    if grid is None:
        return None
    centres, d, step, covered = grid
    s_min = max(int(np.ceil(spacing_min / step - 1e-10)), 1)
    s_max = min(int(np.floor(spacing_max / step + 1e-10)), d.size)
    if s_min > s_max:
        return None
    n = d.size
    m_min = max(int(np.floor(n / s_max)), 1)
    m_max = max(int(np.ceil(n / s_min)) + 1, m_min)
    # A multi-year baseline can imply millions of bins. Bound the optional
    # fallback's working memory before allocating the backtracking table or
    # NumPy's contiguous argmax window.
    if n * (4 * m_max + 8 * (s_max - s_min + 1)) > 128 * 1024**2:
        return None
    back = np.empty((m_max, n), dtype=np.int32)
    gamma = np.full(n, -np.inf)
    gamma[:s_max] = d[:s_max]
    best_score = -np.inf
    best_end = best_m = 0
    for m in range(1, m_max + 1):
        if m > 1:
            back[m - 1], previous = _window_argmax(gamma, s_min, s_max)
            gamma = previous + d
        if m >= m_min:
            end = n - s_max + int(np.argmax(gamma[-s_max:]))
            score = gamma[end] / np.sqrt(m)
            if score > best_score:
                best_score, best_end, best_m = score, end, m
    if not best_m:
        return None
    path = [best_end]
    for k in range(best_m - 1, 0, -1):
        path.append(back[k, path[-1]])
    indices = np.asarray(path[::-1])
    times = centres[indices[covered[indices]]]
    if not times.size:
        return None
    return QATSResult(
        times, float(best_score), times.size, (float(spacing_min), float(spacing_max))
    )


def qats_around_period(time, flux, duration, period, fraction=SPACING_FRACTION):
    """QATS with spacings within ``period x (1 +- fraction)``."""
    return qats(time, flux, duration, period * (1 - fraction), period * (1 + fraction))


def covered_epoch_count(time, period, t0, duration) -> int:
    """Epochs ``t0 + n*period`` with data within half a duration."""
    t = np.sort(np.asarray(time, dtype=float)[np.isfinite(time)])
    if t.size == 0 or not (period > 0 and duration > 0):
        return 0
    n = np.arange(np.ceil((t[0] - t0) / period), np.floor((t[-1] - t0) / period) + 1)
    tc = t0 + n * period
    lo, hi = np.searchsorted(t, tc - duration / 2), np.searchsorted(t, tc + duration / 2)
    return int(np.sum(hi > lo))
