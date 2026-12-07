"""Empirical null for the O-C test on active stars (issue #105).

The chi-square p-value of the linear ephemeris assumes the timing errors are right.
On spotted stars they are too small, and windows with no transit in them also
"show" TTVs. These tests check the off-phase controls, the constant-period
injections and the O-C nuisance diagnostics on synthetic light curves.
"""

import numpy as np
import pytest

from quicklook.ttv import TransitTime, fit_transit_times, trapezoid, ttv_statistics
from quicklook.ttv_null import (
    CONTROL_PHASES,
    NullResult,
    empirical_null,
    injection_phases,
    local_slopes,
    oc_rank_correlation,
    rotation_phase_pvalue,
    null_statistic,
)

CADENCE = 2 / 1440
PERIOD, T0, DUR, DEPTH = 2.5, 0.7, 0.1, 4e-3
DELTA = DUR  # default window: +-1 duration


def _white(seed, span=27.0, noise=8e-4):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, span, CADENCE)
    return t, 1 + rng.normal(0, noise, t.size)


def _ar1(n, rng, sigma=6e-4, phi=0.97):
    x = np.empty(n)
    x[0] = rng.normal(0, sigma)
    innovations = rng.normal(0, sigma * np.sqrt(1 - phi**2), n)
    for i in range(1, n):
        x[i] = phi * x[i - 1] + innovations[i]
    return x


def _add_transits(t, f, shift_of_epoch, depth=DEPTH):
    out = f.copy()
    for k in range(int((t[-1] - T0) / PERIOD) + 1):
        out = out - depth * trapezoid(t, T0 + k * PERIOD + shift_of_epoch(k), DUR)
    return out


def _trapezoid_timer(time, flux, error, period, t0):
    """Raw trapezoid fits, no red-noise inflation: the miscalibrated case."""
    return fit_transit_times(time, flux, period, t0, DUR, DELTA)


def _tt(epoch, tc, err=1e-3):
    return TransitTime(epoch, tc, err, DUR, DEPTH, 10.0)


# --- result object ------------------------------------------------------------------


@pytest.mark.unit
def test_fap_counts_injections_at_least_as_extreme_with_add_one_rule():
    result = NullResult(
        statistic=1e-4,
        control_phases=CONTROL_PHASES,
        control_statistics=(0.5, np.nan, 0.2),
        injection_statistics=(1e-6, 0.3, 0.6, np.nan),
        n_requested=4,
    )

    assert result.n_injections == 3
    assert result.fap == pytest.approx((1 + 1) / (1 + 3))
    assert result.injection_reaches is True
    assert result.control_fires is False


@pytest.mark.unit
def test_control_fires_below_the_detection_threshold():
    result = NullResult(1e-5, CONTROL_PHASES, (1e-4, 0.5, 0.5), (), 0)

    assert result.control_fires is True
    assert np.isnan(result.fap) and result.injection_reaches is None


@pytest.mark.unit
def test_statistic_is_the_larger_of_the_plain_and_robust_pvalues():
    times = [_tt(k, T0 + k * PERIOD + (0.01 if k == 2 else 0.0)) for k in range(6)]

    stat = null_statistic(times)

    s = ttv_statistics(times)
    assert stat == max(s.pvalue, s.pvalue_robust)
    assert stat > s.pvalue  # one outlier: the robust p-value decides
    assert np.isnan(null_statistic(times[:2]))


# --- injection phases --------------------------------------------------------------


@pytest.mark.unit
def test_injection_phases_keep_clear_of_the_real_transit():
    rng = np.random.default_rng(0)
    phases = injection_phases(200, PERIOD, min_separation=0.5, rng=rng)

    distance = np.minimum(phases, 1 - phases) * PERIOD
    assert phases.size == 200 and distance.min() >= 0.5


@pytest.mark.unit
def test_no_injection_phase_when_the_period_is_too_short():
    assert injection_phases(5, 1.0, min_separation=0.6, rng=np.random.default_rng(0)).size == 0


# --- empirical null on synthetic light curves ---------------------------------------


@pytest.mark.unit
def test_strong_ttv_beats_every_injection_and_every_control():
    t, f = _white(1)
    f = _add_transits(t, f, lambda k: 0.012 * np.sin(2 * np.pi * k / 4.7))
    real = _trapezoid_timer(t, f, None, PERIOD, T0)

    result = empirical_null(
        t,
        f,
        None,
        PERIOD,
        T0,
        DUR,
        DEPTH,
        DELTA,
        null_statistic(real),
        _trapezoid_timer,
        n_injections=8,
        rng=np.random.default_rng(2),
    )

    assert result.statistic < 1e-6
    assert result.n_injections >= 6
    assert result.injection_reaches is False
    assert result.control_fires is False


@pytest.mark.unit
def test_red_noise_false_alarm_is_matched_by_injections():
    # Uninflated errors in AR(1) noise: the analytic test fires on a constant
    # period, but injected constant-period transits fire just as readily.
    fired, reached = 0, 0
    for seed in range(6):
        rng = np.random.default_rng(seed)
        t = np.arange(0.0, 27.0, CADENCE)
        f = 1 + rng.normal(0, 5e-4, t.size) + _ar1(t.size, rng)
        f = _add_transits(t, f, lambda k: 0.0)
        stat = null_statistic(_trapezoid_timer(t, f, None, PERIOD, T0))
        if not stat < 1e-3:
            continue
        fired += 1
        result = empirical_null(
            t,
            f,
            None,
            PERIOD,
            T0,
            DUR,
            DEPTH,
            DELTA,
            stat,
            _trapezoid_timer,
            n_injections=10,
            rng=np.random.default_rng(100 + seed),
        )
        reached += bool(result.injection_reaches or result.control_fires)

    assert fired >= 2  # the analytic p-value is miscalibrated here
    assert reached >= fired - 1


@pytest.mark.unit
def test_controls_time_windows_without_the_real_transit():
    seen = []

    def spy(time, flux, error, period, t0):
        seen.append(((t0 - T0) / period) % 1)
        return ()

    t, f = _white(3)
    empirical_null(t, f, None, PERIOD, T0, DUR, DEPTH, DELTA, 0.5, spy, n_injections=0)

    assert np.allclose(sorted(seen), CONTROL_PHASES)


@pytest.mark.unit
def test_real_transit_windows_are_removed_before_timing():
    removed = []

    def spy(time, flux, error, period, t0):
        phase = (time - T0 + period / 2) % period - period / 2
        removed.append(np.min(np.abs(phase)))
        return ()

    t, f = _white(4)
    empirical_null(
        t,
        f,
        None,
        PERIOD,
        T0,
        DUR,
        DEPTH,
        DELTA,
        0.5,
        spy,
        n_injections=3,
        rng=np.random.default_rng(0),
    )

    assert min(removed) > DELTA + DUR / 2


# --- nuisance diagnostics ------------------------------------------------------------


@pytest.mark.unit
def test_local_slopes_recover_a_linear_trend_around_each_transit():
    t = np.arange(0.0, 10.0, CADENCE)
    f = 1 + 2e-3 * np.sin(2 * np.pi * t / 4.0)
    times = [_tt(k, T0 + k * PERIOD) for k in range(4)]

    slope, curvature = local_slopes(t, f, times, DUR, half_window=3 * DUR)

    expected = 2e-3 * 2 * np.pi / 4.0 * np.cos(2 * np.pi * np.array([tt.tc for tt in times]) / 4.0)
    np.testing.assert_allclose(slope, expected, rtol=0.05)  # quadratic over +-0.3 d
    assert slope.shape == curvature.shape == (4,)


@pytest.mark.unit
def test_local_slopes_are_nan_without_enough_cadences():
    t = np.arange(0.0, 1.0, CADENCE)
    slope, curvature = local_slopes(t, np.ones_like(t), [_tt(5, 20.0)], DUR, half_window=0.3)

    assert np.isnan(slope[0]) and np.isnan(curvature[0])


@pytest.mark.unit
def test_rank_correlation_needs_enough_points():
    rho, p = oc_rank_correlation(np.arange(8.0), 3 * np.arange(8.0))
    assert rho == pytest.approx(1.0) and p < 0.01
    assert np.isnan(oc_rank_correlation(np.arange(3.0), np.arange(3.0))[0])


@pytest.mark.unit
def test_rotation_phase_test_detects_oc_locked_to_rotation():
    rng = np.random.default_rng(5)
    tcs = T0 + np.arange(12) * PERIOD
    prot = 3.7
    err = np.full(tcs.size, 1e-3)
    locked = 4e-3 * np.cos(2 * np.pi * tcs / prot) + rng.normal(0, 3e-4, tcs.size)
    unlocked = rng.normal(0, 1e-3, tcs.size)

    assert rotation_phase_pvalue(tcs, locked, err, prot) < 1e-3
    assert rotation_phase_pvalue(tcs, unlocked, err, prot) > 0.01
    assert np.isnan(rotation_phase_pvalue(tcs[:3], locked[:3], err[:3], prot))
