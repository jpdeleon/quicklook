"""The rotation GLS stays affordable on multi-year baselines (offline).

``init_gls`` searches 0.1 d up to 0.98 x the baseline on a grid that is ten times
finer than 1/baseline, over every cadence. ``--sector all`` on a 5 year target
(490k points, 200k frequencies) took ~1 h per periodogram. Cheap searches must
be left exactly as they were.
"""

import numpy as np
import pytest

from quicklook import gls_cost
from quicklook.gls import Gls
from quicklook.gls_cost import limit_gls_cost

P_ROT = 4.6
CADENCE = 2 / 1440


def _series(span, cadence=CADENCE, *, errors=True, seed=0):
    rng = np.random.default_rng(seed)
    t = np.arange(0, span, cadence)
    y = 1 + 0.01 * np.sin(2 * np.pi * t / P_ROT) + rng.normal(0, 1e-3, t.size)
    rows = [t, y] + ([np.full_like(t, 1e-3)] if errors else [])
    return np.array(rows)


def _n_frequencies(span, ofac, pbeg=0.1, pend=None):
    pend = 0.98 * span if pend is None else pend
    return (1 / pbeg - 1 / pend) * span * ofac


@pytest.mark.unit
def test_cheap_search_is_returned_untouched():
    data = _series(27)  # one sector: ~2.7e3 frequencies x 2e4 points

    out, ofac = limit_gls_cost(data, 0.1, 26.5)

    assert out is data
    assert ofac == gls_cost.GLS_OVERSAMPLING


@pytest.mark.unit
def test_long_baseline_caps_the_frequency_grid_before_touching_the_data():
    data = _series(1500, cadence=20 / 1440)  # 1e5 points, 1.5e5 frequencies at ofac 10

    out, ofac = limit_gls_cost(data, 0.1, 1470)

    assert out.shape[1] <= data.shape[1]
    assert 1.0 <= ofac < gls_cost.GLS_OVERSAMPLING
    assert _n_frequencies(1500, ofac) <= gls_cost.GLS_MAX_FREQUENCIES * 1.01


@pytest.mark.unit
def test_dense_series_is_binned_to_the_work_budget():
    data = _series(1500)  # 1.1e6 points

    out, ofac = limit_gls_cost(data, 0.1, 1470)

    work = out.shape[1] * _n_frequencies(1500, ofac)
    assert out.shape[1] < data.shape[1] / 4
    assert work <= gls_cost.GLS_MAX_WORK * 1.01
    assert np.all(np.diff(out[0]) > 0)
    assert np.isfinite(out).all()


@pytest.mark.unit
def test_binned_errors_are_errors_of_the_mean():
    data = _series(1500)

    out, _ = limit_gls_cost(data, 0.1, 1470)

    n_per_bin = data.shape[1] / out.shape[1]
    assert np.median(out[2]) == pytest.approx(1e-3 / np.sqrt(n_per_bin), rel=0.2)


@pytest.mark.unit
def test_series_without_errors_stays_two_rows():
    data = _series(1500, errors=False)

    out, _ = limit_gls_cost(data, 0.1, 1470)

    assert out.shape[0] == 2
    assert out.shape[1] < data.shape[1]


@pytest.mark.unit
def test_non_finite_points_are_dropped_when_binning():
    data = _series(1500)
    data[1, ::7] = np.nan

    out, _ = limit_gls_cost(data, 0.1, 1470)

    assert np.isfinite(out).all()
    assert out[1].mean() == pytest.approx(1.0, abs=1e-3)


@pytest.mark.unit
def test_data_coarser_than_the_largest_bin_is_not_binned():
    t = np.arange(0, 1500, 0.5)  # 12 h cadence: binning cannot reduce N
    data = np.array([t, np.ones_like(t)])

    out, _ = limit_gls_cost(data, 0.1, 1470, max_work=1e6)

    assert out.shape[1] == data.shape[1]


@pytest.mark.unit
def test_limited_search_recovers_the_same_rotation_period():
    data = _series(60, cadence=10 / 1440)  # 8.6e3 points x 6e3 frequencies
    kw = {"max_frequencies": 3000, "max_work": 1e7}

    out, ofac = limit_gls_cost(data, 0.1, 59, **kw)
    full = Gls(data, Pbeg=0.1, Pend=59)
    limited = Gls(out, Pbeg=0.1, Pend=59, ofac=ofac)

    assert out.shape[1] <= data.shape[1] / 3  # 30 min bins of a 10 min series
    assert limited.nf < full.nf
    assert full.best["P"] == pytest.approx(P_ROT, rel=0.02)
    assert limited.best["P"] == pytest.approx(full.best["P"], rel=0.01)
    assert limited.best["amp"] == pytest.approx(full.best["amp"], rel=0.05)


@pytest.mark.unit
def test_work_above_budget_is_reported(monkeypatch):
    warnings = []
    monkeypatch.setattr(gls_cost.logger, "warning", warnings.append)
    t = np.arange(0, 3000, 1 / 48)
    out, ofac = limit_gls_cost(np.array([t, np.ones_like(t)]), 0.1, 2940)
    assert out.shape[1] * _n_frequencies(3000, ofac) > gls_cost.GLS_MAX_WORK
    assert len(warnings) == 1
    assert "budget" in warnings[0]
