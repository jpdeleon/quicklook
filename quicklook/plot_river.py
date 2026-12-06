"""River diagram for the TTV search (#42, step 5).

Each row is one orbit of the timed ephemeris and each column a phase bin
around the predicted mid-transit, coloured by flux. A strictly periodic
signal is a vertical stripe; transit-timing variations make it wiggle or
drift, and a wrong period makes it slant. TTVs smear the phase-folded
transit that box searches rely on, which is how they bias BLS-type
detection (Leleu et al. 2021, A&A 655, A66). Fitted mid-times and
single-event detections are overplotted.
"""

from __future__ import annotations

import matplotlib.pyplot as pl
import numpy as np

HOURS_PER_DAY = 24.0
MINUTES_PER_DAY = 1440.0
RIVER_HALF_WIDTH = 3.0  # durations shown on each side of the prediction
RIVER_PHASE_BINS = 60
MIN_RIVER_EPOCHS = 2


def river_matrix(time, flux, period, t0, duration, half_width=RIVER_HALF_WIDTH):
    """Binned flux on an (epoch x phase) grid.

    Returns ``(epochs, phase_edges_hours, image)``. ``image`` is NaN where a
    bin has no data, and covers every epoch from the first to the last
    observed orbit, so data gaps show up as blank rows.
    """
    t, f = np.asarray(time, dtype=float), np.asarray(flux, dtype=float)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    half = half_width * duration
    epoch = np.round((t - t0) / period).astype(int)
    dt = t - (t0 + epoch * period)
    near = np.abs(dt) < half
    edges = np.linspace(-half, half, RIVER_PHASE_BINS + 1)
    if not near.any():
        return np.array([], dtype=int), edges * HOURS_PER_DAY, np.empty((0, RIVER_PHASE_BINS))
    epochs = np.arange(epoch[near].min(), epoch[near].max() + 1)
    col = np.clip(np.digitize(dt[near], edges) - 1, 0, RIVER_PHASE_BINS - 1)
    row = epoch[near] - epochs[0]
    shape = (epochs.size, RIVER_PHASE_BINS)
    sums = np.zeros(shape)
    counts = np.zeros(shape)
    np.add.at(sums, (row, col), f[near])
    np.add.at(counts, (row, col), 1)
    with np.errstate(invalid="ignore"):
        image = np.where(counts > 0, sums / counts, np.nan)
    return epochs, edges * HOURS_PER_DAY, image


def _offsets_hours(t_values, period, t0):
    t_values = np.asarray(t_values, dtype=float)
    epoch = np.round((t_values - t0) / period)
    return epoch, (t_values - (t0 + epoch * period)) * HOURS_PER_DAY


def plot_river(time, flux, period, t0, duration, times=(), event_t0s=(), ax=None):
    """River diagram with fitted mid-times (white) and single events (red)."""
    ax = pl.gca() if ax is None else ax
    epochs, edges, image = river_matrix(time, flux, period, t0, duration)
    if epochs.size < MIN_RIVER_EPOCHS:
        ax.text(0.5, 0.5, "Too few orbits", ha="center", va="center", transform=ax.transAxes)
        return ax
    finite = image[np.isfinite(image)]
    lo, hi = np.percentile(finite, [2, 98]) if finite.size else (0, 1)
    mesh = ax.pcolormesh(
        edges,
        np.append(epochs, epochs[-1] + 1) - 0.5,
        image,
        cmap="gray",
        vmin=lo,
        vmax=hi,
        shading="flat",
    )
    pl.colorbar(mesh, ax=ax, pad=0.01).set_label("Flux")
    if len(times):
        tc = [tt.tc for tt in times]
        ep, off = _offsets_hours(tc, period, t0)
        ax.plot(off, ep, "o", mfc="none", mec="C1", ms=6, label="fitted mid-time")
    if len(event_t0s):
        ep, off = _offsets_hours(event_t0s, period, t0)
        inside = np.abs(off) < edges[-1]
        ax.plot(off[inside], ep[inside], "x", color="C3", ms=7, label="single event")
    ax.axvline(0, color="C0", lw=0.8, ls="--")
    ax.set_xlabel("Hours from linear ephemeris")
    ax.set_ylabel("Epoch")
    ax.set_title(f"River diagram, P = {period:.4f} d")
    if len(times) or len(event_t0s):
        ax.legend(fontsize="small", loc="upper right")
    return ax


def plot_river_figure(
    time, flux, period, t0, duration, times=(), event_t0s=(), stats=None, title=""
):
    """River diagram with the O-C (minutes) beside it, sharing the epoch axis."""
    fig, (ax_river, ax_oc) = pl.subplots(
        1, 2, figsize=(11, 6), sharey=True, gridspec_kw={"width_ratios": [3, 1]}
    )
    plot_river(time, flux, period, t0, duration, times, event_t0s, ax=ax_river)
    if stats is not None and getattr(stats, "n", 0):
        ax_oc.errorbar(
            stats.oc * MINUTES_PER_DAY,
            stats.epochs,
            xerr=stats.oc_err * MINUTES_PER_DAY,
            fmt="o",
            color="C1",
        )
        ax_oc.axvline(0, color="k", lw=0.8)
    else:
        ax_oc.text(0.5, 0.5, "No O-C", ha="center", va="center", transform=ax_oc.transAxes)
    ax_oc.set_xlabel("O-C (min)")
    ax_oc.set_title("O-C")
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    return fig
