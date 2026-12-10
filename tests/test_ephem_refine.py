"""Linear-ephemeris refinement from per-sector transit mid-time offsets."""

import numpy as np
import pytest

from quicklook.ephem_refine import MIN_TIMED_SECTORS, refine_from_offsets

PERIOD = 2.170207  # TLS grid value for TOI-1355 b
T0 = 2853.5914
TRUE_PERIOD = 2.170263
TRUE_T0 = T0 + 0.0021
SECTOR_EPOCHS = np.array([7.0, 18.0, 253.0, 271.0, 342.0])


def _offsets(epochs, period=PERIOD, t0=T0, true_period=TRUE_PERIOD, true_t0=TRUE_T0):
    """Offsets of the true transit times from the (period, t0) ephemeris."""
    return (true_t0 + epochs * true_period) - (t0 + epochs * period)


def test_recovers_period_and_t0_from_drifting_offsets():
    t_mid = T0 + SECTOR_EPOCHS * PERIOD
    dt0 = _offsets(SECTOR_EPOCHS)
    err = np.full(dt0.size, 1e-4)

    refined = refine_from_offsets(PERIOD, T0, t_mid, dt0, err)

    assert refined.period == pytest.approx(TRUE_PERIOD, abs=1e-9)
    assert refined.t0 == pytest.approx(TRUE_T0, abs=1e-7)
    assert refined.n_timed == SECTOR_EPOCHS.size
    assert 0 < refined.period_err < 1e-5
    assert 0 < refined.t0_err < 1e-3


def test_offsets_are_measured_at_the_sector_median_time():
    """t_mid is a sector's median in-transit time, not a transit centre."""
    t_mid = T0 + (SECTOR_EPOCHS + 0.37) * PERIOD
    refined = refine_from_offsets(PERIOD, T0, t_mid, _offsets(SECTOR_EPOCHS), np.full(5, 1e-4))
    assert refined.period == pytest.approx(TRUE_PERIOD, abs=1e-9)


def test_scatter_beyond_the_errors_inflates_the_uncertainty():
    t_mid = T0 + SECTOR_EPOCHS * PERIOD
    err = np.full(5, 1e-4)
    clean = refine_from_offsets(PERIOD, T0, t_mid, _offsets(SECTOR_EPOCHS), err)
    jitter = np.array([3, -3, 3, -3, 3]) * 1e-4
    noisy = refine_from_offsets(PERIOD, T0, t_mid, _offsets(SECTOR_EPOCHS) + jitter, err)
    assert noisy.period_err > clean.period_err


def test_needs_enough_timed_sectors():
    t_mid = T0 + SECTOR_EPOCHS * PERIOD
    dt0 = _offsets(SECTOR_EPOCHS)
    err = np.array([1e-4, 1e-4, np.nan, 0.0, 1e-4])  # two sectors are untimed
    assert MIN_TIMED_SECTORS == 3
    assert refine_from_offsets(PERIOD, T0, t_mid, dt0, err).n_timed == 3
    err[0] = np.nan
    assert refine_from_offsets(PERIOD, T0, t_mid, dt0, err) is None


def test_sectors_in_a_single_epoch_cannot_fix_a_period():
    t_mid = np.full(3, T0 + 10 * PERIOD)
    assert refine_from_offsets(PERIOD, T0, t_mid, np.zeros(3), np.full(3, 1e-4)) is None
