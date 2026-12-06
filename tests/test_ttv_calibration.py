"""Calibration of the trapezoid-fit TTV test in correlated noise (#42 steps 5-6).

Synthetic sectors with white + AR(1) (ARIMA(1,0,0)) noise, as in
``scripts/calibrate_ttv_pvalue.py`` (which runs the full injection campaign).
"""

import numpy as np
import pytest

from quicklook.ttv import (
    default_delta,
    fit_transit_times,
    inflate_errors,
    red_noise_beta,
    trapezoid,
    ttv_statistics,
)
from quicklook.ttv_pipeline import TTV_DETECTION_SNR_MIN

CADENCE = 2 / 1440
PERIOD, T0, DURATION = 2.5, 0.7, 0.1
WHITE, RED, PHI = 8e-4, 4e-4, 0.97
DELTA = default_delta(PERIOD, DURATION)


def _ar1(n, rng):
    innovations = rng.normal(0, RED * np.sqrt(1 - PHI**2), n)
    x = np.empty(n)
    x[0] = rng.normal(0, RED)
    for i in range(1, n):
        x[i] = PHI * x[i - 1] + innovations[i]
    return x


def _light_curve(seed, depth, ttv=False):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, 27.0, CADENCE)
    f = 1 + rng.normal(0, WHITE, t.size) + _ar1(t.size, rng)
    for k in range(int((t[-1] - T0) / PERIOD) + 1):
        shift = 0.015 * np.sin(2 * np.pi * k / 5.3) if ttv else 0.0
        f -= depth * trapezoid(t, T0 + k * PERIOD + shift, DURATION)
    return t, f


def _timed(seed, depth, ttv=False):
    t, f = _light_curve(seed, depth, ttv)
    raw = fit_transit_times(t, f, PERIOD, T0, DURATION, DELTA)
    beta = red_noise_beta(t, f, PERIOD, T0, DURATION)
    return t, f, raw, inflate_errors(raw, beta)


def _chi2_dof(times):
    eph = ttv_statistics(times).ephemeris
    return eph.chi2 / eph.dof


def test_beta_inflation_brings_oc_chi2_near_one_in_ar1_noise():
    # Kalman et al. (2022): white-noise fits understate errors in ARIMA noise.
    raw, inflated = [], []
    for seed in range(20):
        _, _, r, i = _timed(seed, 3e-3)
        raw.append(_chi2_dof(r))
        inflated.append(_chi2_dof(i))
    assert np.median(raw) > 2.0
    assert 0.4 < np.median(inflated) < 1.5


def _median_snr(times):
    return float(np.median([tt.snr for tt in times]))


@pytest.mark.parametrize("seed", [9, 31, 48])
def test_low_snr_raw_false_alarms_are_removed_by_the_snr_gate(seed):
    # Linear ephemeris at per-transit S/N ~ 8: non-Gaussian mid-times make the
    # raw chi-square test flag a TTV (Judkovsky et al. 2023); the vetting
    # step's S/N gate is what rejects it.
    _, _, raw, inflated = _timed(seed, 1e-3)
    assert ttv_statistics(inflated).detected
    assert _median_snr(raw) < TTV_DETECTION_SNR_MIN


def test_null_above_the_snr_gate_is_not_flagged():
    flagged = 0
    for seed in range(20):
        _, _, raw, inflated = _timed(seed, 1.5e-3)
        assert _median_snr(raw) >= TTV_DETECTION_SNR_MIN
        flagged += ttv_statistics(inflated).detected
    assert flagged == 0


def test_injected_ttv_above_the_snr_gate_is_recovered():
    recovered = 0
    for seed in range(5):
        _, _, raw, inflated = _timed(10_000 + seed, 3e-3, ttv=True)
        assert _median_snr(raw) >= TTV_DETECTION_SNR_MIN
        recovered += ttv_statistics(inflated).detected
    assert recovered == 5
