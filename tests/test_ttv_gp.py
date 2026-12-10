"""Offline timing calibration on Kepler Q14/Q15 PDCSAP photometry from MAST."""

from itertools import product
from pathlib import Path

import numpy as np
from scipy import stats
from scipy.signal import lfilter

from quicklook import ttv_gp
from quicklook.ttv import trapezoid
from quicklook.ttv_gp import fit_gp_times, integrated_trapezoid

SYN_CADENCE = 10 / 1440
SYN_PERIOD, SYN_T0, SYN_DUR = 3.0, 1.0, 0.12


def test_integrated_trapezoid_matches_exposure_quadrature():
    t = np.linspace(-0.12, 0.12, 97)
    exposure = 0.02043
    samples = (np.arange(1000) + 0.5) / 1000 - 0.5
    expected = trapezoid(t[:, None] + exposure * samples, 0, 0.18).mean(axis=1)
    np.testing.assert_allclose(integrated_trapezoid(t, 0, 0.18, exposure), expected, atol=1e-6)


def _synthetic(shifts, depth=3e-3, noise=5e-4, seed=1):
    """White-noise light curve with transits at SYN_T0 + k * SYN_PERIOD + shifts[k]."""
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, SYN_T0 + len(shifts) * SYN_PERIOD, SYN_CADENCE)
    centers = SYN_T0 + np.arange(len(shifts)) * SYN_PERIOD + np.asarray(shifts)
    f = 1 + rng.normal(0, noise, t.size)
    for tc in centers:
        f -= depth * trapezoid(t, tc, SYN_DUR)
    return t, f, np.full_like(f, noise)


def test_unconverged_shape_fit_restarts_from_where_it_stopped(monkeypatch):
    calls = []
    real = ttv_gp._fit_shared_shape

    def fails_first(windows, cost, start, limit):
        calls.append(np.array(start))
        fit = real(windows, cost, start, limit)
        if len(calls) == 1:
            fit.success = False
        return fit

    monkeypatch.setattr(ttv_gp, "_fit_shared_shape", fails_first)
    t, f, e = _synthetic(np.zeros(8))
    times, detrended = fit_gp_times(t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE)
    assert len(calls) == 2
    assert len(times) == 8
    assert detrended is not None


def test_noise_scale_keeps_plausible_values_and_floors_chance_lows():
    # A noisier window inflates its errors unchanged.
    assert ttv_gp._noise_scale(30.0, 10) == 3.0
    # A near-zero chi2 in a short window is floored at the 1% tail of chi2/dof.
    floor = stats.chi2.ppf(ttv_gp._SCALE_FLOOR_QUANTILE, 8) / 8
    assert ttv_gp._noise_scale(1e-6, 8) == floor
    assert 0.1 < floor < 1
    # Long windows allow less room below the GP's own noise.
    assert ttv_gp._noise_scale(0.0, 800) > floor


def test_epochs_rejected_after_the_fit_are_refit_without(monkeypatch):
    # Epoch 8 sits just beyond +-delta: it seeds at the edge, the fit pins it
    # there and the edge cut rejects it. The shared shape is then refit
    # without its partial transit.
    shifts = np.r_[np.zeros(8), 1.05 * SYN_DUR]
    t, f, e = _synthetic(shifts)
    sizes = []
    real = ttv_gp._solve

    def spy(windows, *args):
        sizes.append(len(windows))
        return real(windows, *args)

    monkeypatch.setattr(ttv_gp, "_solve", spy)
    times, _ = fit_gp_times(t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE)
    assert sizes == [9, 8]
    assert sorted(m.epoch for m in times) == list(range(8))
    assert abs(times[0].depth - 3e-3) < 3e-4


def test_reusable_timer_matches_fit_gp_times():
    shifts = 0.01 * np.sin(np.arange(8))
    t, f, e = _synthetic(shifts)
    times, _ = fit_gp_times(t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE)

    made = ttv_gp.make_gp_timer(t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE)
    assert made is not None
    timer, (tp, fp, ep) = made
    again = timer(tp, fp, ep, SYN_PERIOD, SYN_T0)

    assert [m.epoch for m in again] == [m.epoch for m in times]
    np.testing.assert_allclose([m.tc for m in again], [m.tc for m in times], rtol=0, atol=1e-9)
    np.testing.assert_allclose([m.tc_err for m in again], [m.tc_err for m in times], rtol=1e-6)


def test_reusable_timer_fits_the_rotation_covariance_once(monkeypatch):
    calls = []
    real = ttv_gp.RotationBaseline.fit

    def counting(*args, **kwargs):
        calls.append(1)
        return real(*args, **kwargs)

    monkeypatch.setattr(ttv_gp.RotationBaseline, "fit", counting)
    t, f, e = _synthetic(np.zeros(8))
    timer, (tp, fp, ep) = ttv_gp.make_gp_timer(
        t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE
    )
    for phase in (0.25, 0.5):
        timer(tp, fp, ep, SYN_PERIOD, SYN_T0 + phase * SYN_PERIOD)

    assert len(calls) == 1


def test_reusable_timer_needs_enough_cadences():
    t = np.arange(5.0)
    assert ttv_gp.make_gp_timer(t, np.ones(5), np.full(5, 1e-3), 3.0, 1.0, 0.1, 0.1, None) is None


def test_too_few_cadences_return_no_plot_flux():
    t = np.arange(5.0)
    assert fit_gp_times(t, np.ones(5), np.full(5, 1e-3), 3.0, 1.0, 0.1, 0.1, None) == ((), None)


def test_native_gp_timing_calibration():
    # MAST products kplr{KIC}-{2012277125453,2013011073258}_llc.fits
    # for Q14 and Q15 respectively. Select SAP_QUALITY == 0
    # and finite TIME, PDCSAP_FLUX and PDCSAP_FLUX_ERR. Divide flux and errors
    # by the median flux and use TIMEDEL (days) for long-cadence integration.
    pulls = []
    for kic, quarter in product(("006184894", "007303287"), (14, 15)):
        with np.load(Path(__file__).parent / "data" / f"kplr{kic}_q{quarter}.npz") as lc:
            t, y, err, exposure = (lc[k] for k in ("time", "flux", "error", "exposure"))
        for phase in range(3):
            period, t0, duration = 2.8, t.min() + 0.9 + 0.73 * phase, 0.18
            epochs = np.rint((t - t0) / period)
            centers = t0 + epochs * period + 0.26 * np.sin(epochs * 1.765 + phase)
            flux = y - 0.008 * integrated_trapezoid(t, centers, duration, exposure)
            times, (plot_time, _) = fit_gp_times(t, flux, err, period, t0, duration, 0.4, exposure)
            np.testing.assert_array_equal(plot_time, t)
            assert len(times) >= 28
            for event in times:
                truth = t0 + event.epoch * period + 0.26 * np.sin(event.epoch * 1.765 + phase)
                pulls.append((event.tc - truth) / event.tc_err)
    assert 0.8 <= np.std(pulls) <= 1.2
    assert 0.63 <= np.mean(np.abs(pulls) <= 1) <= 0.73


def test_window_clips_positive_flare_and_preserves_dip():
    class Baseline:
        def log_likelihood(self, t, y, dy):
            return 0.0

    t = np.linspace(-0.1, 0.1, 41)
    f = np.ones_like(t)
    f[15:20] -= 0.01
    f[20:23] += 0.02
    (window,) = ttv_gp._windows(t, f, np.full_like(t, 0.001), [(0, 0.0)], 0.11, Baseline())
    assert list(window.time) == list(np.delete(t, [20, 21, 22]))
    assert sum(window.flux < 1) == 5


def test_control_requires_coverage_and_finds_timing_like_asymmetry():
    from quicklook.ttv_null import null_statistic

    t, f, e = _synthetic(np.zeros(12), depth=0)
    phase = SYN_T0 + SYN_PERIOD / 2
    epochs = np.rint((t - phase) / SYN_PERIOD)
    offset = t - phase - epochs * SYN_PERIOD
    # Opposite ingress/egress perturbations, varying from epoch to epoch.
    f += (
        0.003
        * np.sin(epochs)
        * (np.exp(-(((offset - 0.05) / 0.012) ** 2)) - np.exp(-(((offset + 0.05) / 0.012) ** 2)))
    )
    _, (t, f, e), control = ttv_gp.make_gp_timer(
        t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE, control_shape=(SYN_DUR, 0.003)
    )
    assert null_statistic(control(t, f, e, SYN_PERIOD, phase)) < 1e-3
    keep = abs(offset) > SYN_DUR
    assert len(control(t[keep], f[keep], e[keep], SYN_PERIOD, phase)) == 0


def test_empirical_ranks_on_constant_period_with_gaussian_process_noise():
    from quicklook.ttv_null import empirical_null, null_statistic

    ranks = []
    n = 5
    for seed in range(16):
        rng = np.random.default_rng(8105 + seed)
        t, f, e = _synthetic(np.zeros(8), seed=seed)
        # Stationary exponential GP sampled as an AR(1) process.
        activity = lfilter([0.0005 * np.sqrt(1 - 0.9**2)], [1, -0.9], rng.normal(size=t.size + 100))
        f += activity[100:]
        timer, arrays = ttv_gp.make_gp_timer(
            t, f, e, SYN_PERIOD, SYN_T0, SYN_DUR, SYN_DUR, SYN_CADENCE
        )
        real = null_statistic(timer(*arrays, SYN_PERIOD, SYN_T0))
        result = empirical_null(
            *arrays,
            SYN_PERIOD,
            SYN_T0,
            SYN_DUR,
            0.003,
            SYN_DUR,
            real,
            timer,
            n_injections=n,
            rng=rng,
        )
        assert result.n_injections == n
        ranks.append(result.fap)
    # The finite-sample reference is uniform on {1/6, ..., 1}.
    cdf = np.mean(np.array(ranks)[:, None] <= (np.arange(1, n + 2) / (n + 1)), axis=0)
    assert max(abs(cdf - np.arange(1, n + 2) / (n + 1))) < 0.34
