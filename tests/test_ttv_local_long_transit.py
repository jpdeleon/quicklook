"""Local TTV diagnostics for transits longer than the default 6 h duration grid (offline).

TOI-4505.01 has 8 h transits. The stacked duration grid stopped at 6 h, so every
mid-time was fitted with a box that was too short and a baseline window that ate
part of the transit, which produced offsets of tens of minutes with no TTV.
"""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib.pyplot as pl
import numpy as np
import pytest

from quicklook import ttv_local
from quicklook.plot_ttv_local import plot_transit_gallery
from quicklook.ttv import trapezoid
from quicklook.ttv_local import run_local_ttv

CADENCE = 2 / 1440
PERIOD, T0, DEPTH, NOISE = 12.0, 1.0, 6e-3, 1e-3
VISITS = ((0.0, 40.0), (300.0, 340.0))


def _star(duration_h, visit_offsets_min=(0, 0), seed=11):
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(a, b, CADENCE) for a, b in VISITS])
    f = 1 + 2e-3 * np.sin(2 * np.pi * t / 9.0) + rng.normal(0, NOISE, t.size)
    for (a, b), off in zip(VISITS, visit_offsets_min):
        for n in range(int(np.ceil((a - T0) / PERIOD)), int((b - T0) / PERIOD) + 1):
            f -= DEPTH * trapezoid(t, T0 + n * PERIOD + off / 1440, duration_h / 24)
    return t, f


def test_half_window_is_unchanged_up_to_six_hours_and_grows_beyond():
    assert ttv_local.half_window(2.5 / 24) == ttv_local.HALF_WINDOW
    assert ttv_local.half_window(6 / 24) == pytest.approx(ttv_local.HALF_WINDOW)
    assert ttv_local.half_window(9 / 24) == pytest.approx(0.45)


def test_long_transit_duration_is_not_pinned_at_the_grid_edge():
    t, f = _star(9.0)
    r = run_local_ttv(t, f, PERIOD, T0, 6 / 24, n_injections=0)
    assert r.duration * 24 == pytest.approx(9.0, abs=1.5)
    assert r.grid_durations[-1] * 24 > ttv_local.DURATION_GRID_H[-1]


def test_long_transit_visit_offsets_recovered():
    offsets = (0, 45)
    t, f = _star(9.0, offsets)
    r = run_local_ttv(t, f, PERIOD, T0, 6 / 24, n_injections=0)
    got = [v.fit.offset * 1440 for v in r.usable_visits()]
    assert len(got) == 2
    assert np.allclose(got, offsets, atol=12)


def test_long_transit_without_ttv_has_small_offsets():
    t, f = _star(9.0)
    r = run_local_ttv(t, f, PERIOD, T0, 6 / 24, n_injections=0)
    oc = np.array([s.fit.offset * 1440 for s in r.usable_singles()])
    assert oc.size >= 6
    assert np.median(np.abs(oc)) < 10


def test_short_transit_duration_grid_is_not_widened():
    t, f = _star(2.5)
    r = run_local_ttv(t, f, PERIOD, T0, 2.5 / 24, n_injections=0)
    assert r.duration * 24 == pytest.approx(2.5, abs=0.6)
    assert np.allclose(r.grid_durations * 24, ttv_local.DURATION_GRID_H)


def _fake_map(peak_h, sharp=1.0, rising=False):
    """Stand-in for ``duration_offset_map`` whose stacked S/N peaks at ``peak_h``."""

    def fake(t, f, period, t0, epochs, sigma, keep=None, durations_h=None):
        h = np.asarray(ttv_local.DURATION_GRID_H if durations_h is None else durations_h, float)
        snr = h if rising else np.exp(-0.5 * ((h - peak_h) / sharp) ** 2)
        return np.zeros(5), h / 24, snr[:, None] * np.ones(5)

    return fake


def test_duration_grid_grows_while_the_best_duration_is_the_last_point(monkeypatch):
    monkeypatch.setattr(ttv_local, "duration_offset_map", _fake_map(8.0))
    _, dur, grid = ttv_local.stacked_duration_map(None, None, 12.0, 0.0, [0], 1.0)
    assert dur[np.argmax(grid[:, 0])] * 24 == pytest.approx(8.0)
    assert dur[-1] * 24 > 8.0
    assert np.allclose(np.diff(dur * 24), 0.25)


def test_duration_grid_growth_stops_at_the_cap(monkeypatch):
    monkeypatch.setattr(ttv_local, "duration_offset_map", _fake_map(0.0, rising=True))
    _, dur, _ = ttv_local.stacked_duration_map(None, None, 12.0, 0.0, [0], 1.0)
    assert dur[-1] * 24 == pytest.approx(ttv_local.DURATION_MAX_H)
    # a 1 d orbit cannot hold a transit past a quarter period (6 h): the grid is unchanged
    _, dur, _ = ttv_local.stacked_duration_map(None, None, 1.0, 0.0, [0], 1.0)
    assert np.allclose(dur * 24, ttv_local.DURATION_GRID_H)


def test_duration_hint_extends_the_grid_even_when_the_short_rows_peak(monkeypatch):
    monkeypatch.setattr(ttv_local, "duration_offset_map", _fake_map(3.0))
    _, dur, _ = ttv_local.stacked_duration_map(None, None, 12.0, 0.0, [0], 1.0)
    assert np.allclose(dur * 24, ttv_local.DURATION_GRID_H)
    _, dur, _ = ttv_local.stacked_duration_map(
        None, None, 12.0, 0.0, [0], 1.0, duration_hint=6.3 / 24
    )
    assert dur[-1] * 24 == pytest.approx(12.5, abs=0.25)


def test_gallery_baseline_window_follows_the_fitted_duration():
    t, f = _star(9.0)
    r = run_local_ttv(t, f, PERIOD, T0, 6 / 24, n_injections=0)
    fig = plot_transit_gallery(r, t, f, "synthetic")
    shown = max(np.max(ax.lines[0].get_xdata()) for ax in fig.axes if ax.lines)
    pl.close(fig)
    assert shown == pytest.approx(ttv_local.half_window(r.duration) * 24, abs=0.5)


def test_no_injection_phase_available_for_long_transit():
    singles, stacks = ttv_local._injection_errors(
        np.array([]),
        np.array([]),
        2,
        1,
        0.5,
        0.01,
        0.001,
        None,
        ttv_local.offset_grid(2),
        10,
        None,
    )
    assert singles.size == stacks.size == 0
