"""River diagram (#42, step 5)."""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as pl
import numpy as np

from quicklook.plot_river import plot_river, plot_river_figure, river_matrix
from quicklook.ttv import fit_transit_times, trapezoid, ttv_statistics

CADENCE = 10 / 1440
PERIOD, T0, DUR, DEPTH = 3.0, 1.0, 0.12, 3e-3
N = 12


def _lc(shifts, gap=None):
    t = np.arange(0.0, T0 + (N - 0.5) * PERIOD, CADENCE)
    if gap is not None:
        t = t[(t < gap[0]) | (t > gap[1])]
    f = 1 + np.random.default_rng(0).normal(0, 3e-4, t.size)
    for k, s in enumerate(shifts):
        f -= DEPTH * trapezoid(t, T0 + k * PERIOD + s, DUR)
    return t, f


def _dip_column(image, edges):
    """Centroid (hours) of the bins deeper than half the transit depth, per row."""
    centres = (edges[:-1] + edges[1:]) / 2
    weight = np.where(1 - image > DEPTH / 2, 1.0, 0.0)
    return (weight * centres).sum(axis=1) / weight.sum(axis=1)


def test_periodic_signal_is_a_vertical_stripe():
    t, f = _lc(np.zeros(N))
    epochs, edges, image = river_matrix(t, f, PERIOD, T0, DUR)
    assert list(epochs) == list(range(N))
    assert image.shape == (N, edges.size - 1)
    assert np.all(np.abs(_dip_column(image, edges)) < 0.3)  # hours


def test_ttvs_make_the_stripe_wiggle_and_gaps_are_blank_rows():
    shifts = 0.06 * np.where(np.arange(N) % 2, 1, -1)  # +-1.44 h
    t, f = _lc(shifts, gap=(9.5, 13.5))  # removes epochs 3 and 4
    epochs, edges, image = river_matrix(t, f, PERIOD, T0, DUR)
    blank = np.all(np.isnan(image), axis=1)
    assert list(epochs[blank]) == [3, 4]
    dips = _dip_column(image[~blank], edges)
    assert np.allclose(dips, shifts[~blank] * 24, atol=0.3)


def test_river_figure_renders_with_fits_events_and_oc():
    shifts = 0.03 * np.sin(np.arange(N))
    t, f = _lc(shifts)
    times = fit_transit_times(t, f, PERIOD, T0, DUR)
    fig = plot_river_figure(
        t, f, PERIOD, T0, DUR, times, [T0 + 2 * PERIOD], ttv_statistics(times), "x"
    )
    ax = fig.axes[0]
    assert ax.get_ylabel() == "Epoch"
    assert {line.get_label() for line in ax.lines} >= {"fitted mid-time", "single event"}
    pl.close(fig)


def test_too_few_orbits_is_reported():
    t = np.arange(0, 2.0, CADENCE)
    fig, ax = pl.subplots()
    plot_river(t, np.ones_like(t), PERIOD, T0, DUR, ax=ax)
    assert ax.texts and "Too few" in ax.texts[0].get_text()
    pl.close(fig)
