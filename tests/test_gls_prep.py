"""Binning and frequency-grid cap that keep the GLS rotation search fast."""

import time as _time

import numpy as np
import pytest

from quicklook.gls import Gls
from quicklook.gls_prep import (
    GLS_BIN_DAYS,
    GLS_DEFAULT_OFAC,
    GLS_MAX_FREQUENCIES,
    bin_for_gls,
    capped_oversampling,
)

P_ROT = 6.3
TWO_MIN = 2 / 1440


def _sectors(starts, cad=TWO_MIN, seed=0, amp=0.01, noise=1e-3):
    rng = np.random.default_rng(seed)
    t = np.concatenate([np.arange(s, s + 27, cad) for s in starts])
    f = 1 + amp * np.sin(2 * np.pi * t / P_ROT) + rng.normal(0, noise, t.size)
    return t, f, np.full_like(f, noise)


@pytest.mark.unit
def test_bins_two_minute_data_to_thirty_minutes():
    t, f, e = _sectors([0])

    tb, fb, eb = bin_for_gls(t, f, e)

    assert tb.size == pytest.approx(t.size / 15, rel=0.01)
    assert np.median(np.diff(tb)) == pytest.approx(GLS_BIN_DAYS, rel=0.01)
    # 15 points per bin: errors shrink by sqrt(15).
    assert np.median(eb) == pytest.approx(1e-3 / np.sqrt(15), rel=0.01)
    assert np.all(np.diff(tb) > 0)


@pytest.mark.unit
def test_bin_means_preserve_a_slow_signal():
    t, f, e = _sectors([0], noise=0.0)

    tb, fb, _ = bin_for_gls(t, f, e)

    model = 1 + 0.01 * np.sin(2 * np.pi * tb / P_ROT)
    assert np.max(np.abs(fb - model)) < 1e-5


@pytest.mark.unit
def test_long_cadence_is_not_binned():
    t, f, e = _sectors([0], cad=30 / 1440)

    tb, fb, eb = bin_for_gls(t, f, e)

    np.testing.assert_array_equal(tb, t)
    np.testing.assert_array_equal(fb, f)
    np.testing.assert_array_equal(eb, e)


@pytest.mark.unit
def test_drops_non_finite_points_and_keeps_missing_errors_missing():
    t, f, _ = _sectors([0])
    f[:100] = np.nan
    t[100:110] = np.inf

    tb, fb, eb = bin_for_gls(t, f)

    assert eb is None
    assert np.all(np.isfinite(tb)) and np.all(np.isfinite(fb))


@pytest.mark.unit
def test_inputs_are_not_modified():
    t, f, e = _sectors([0])
    copies = [a.copy() for a in (t, f, e)]

    bin_for_gls(t, f, e)

    for a, c in zip((t, f, e), copies):
        np.testing.assert_array_equal(a, c)


@pytest.mark.unit
@pytest.mark.parametrize("n", [0, 1])
def test_tiny_inputs_pass_through(n):
    tb, fb, eb = bin_for_gls(np.arange(n, dtype=float), np.ones(n), None)
    assert tb.size == fb.size == n and eb is None


@pytest.mark.unit
def test_single_sector_grid_keeps_full_oversampling():
    assert capped_oversampling(0.1, 13.0, 27.0) == GLS_DEFAULT_OFAC


@pytest.mark.unit
def test_multi_year_grid_is_capped():
    ofac = capped_oversampling(0.1, 2500.0, 2600.0)

    assert ofac < GLS_DEFAULT_OFAC
    assert (1 / 0.1 - 1 / 2500.0) * 2600.0 * ofac == pytest.approx(GLS_MAX_FREQUENCIES)


@pytest.mark.unit
def test_oversampling_never_drops_below_one():
    assert capped_oversampling(0.1, 1e5, 1e6) == 1.0


@pytest.mark.unit
@pytest.mark.parametrize("baseline", [0.0, np.nan])
def test_unusable_baseline_keeps_default(baseline):
    assert capped_oversampling(0.1, 10.0, baseline) == GLS_DEFAULT_OFAC


@pytest.mark.slow
def test_multi_year_rotation_search_is_fast_and_finds_the_period():
    # Seven 2-min sectors over ~6 yr: ~136k points. Unbinned at ofac=10 this
    # grid is ~2e5 frequencies (an hour or more); binned and capped it is seconds.
    t, f, e = _sectors([0, 30, 60, 700, 730, 2100, 2130])
    tb, fb, eb = bin_for_gls(t, f, e)
    pbeg, pend = 0.1, 0.98 * np.ptp(tb)

    start = _time.perf_counter()
    gls = Gls([tb, fb, eb], Pbeg=pbeg, Pend=pend, ofac=capped_oversampling(pbeg, pend, np.ptp(tb)))
    elapsed = _time.perf_counter() - start

    assert gls.best["P"] == pytest.approx(P_ROT, rel=0.01)
    assert gls.nf <= GLS_MAX_FREQUENCIES + 1
    assert elapsed < 60


@pytest.mark.unit
def test_high_uncertainty_measurement_has_little_effect_on_bin():
    time, flux, err = bin_for_gls([0, 0.001], [1, 2], [0.001, 0.1])
    assert flux[0] == pytest.approx(1 + 1 / 10001)
    assert time[0] == pytest.approx(0.001 / 10001)
    assert err[0] == pytest.approx(1 / np.sqrt(1000100))
