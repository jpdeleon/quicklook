"""Physical transit fit on the phase-folded light curve (b free)."""

import numpy as np
import pytest
from transitleastsquares.transit_model import light_curve

from quicklook.fold_fit import LIMB_DARKENING, fit_folded_transit, model_flux

PERIOD = 2.17
CADENCE = 2 / 1440
NOISE = 1e-3


def _folded(rp, b, a_rs, seed=0, n_transits=40, noise=NOISE):
    """Folded phase (days) and flux for ``n_transits`` stacked transits."""
    rng = np.random.default_rng(seed)
    one = np.arange(-0.25, 0.25, CADENCE)
    phase = np.tile(one, n_transits) + rng.uniform(-CADENCE / 2, CADENCE / 2, one.size * n_transits)
    inc = np.degrees(np.arccos(b / a_rs))
    flux = light_curve(phase, 0.0, PERIOD, rp, a_rs, inc, 0.0, 90.0, LIMB_DARKENING, "quadratic")
    return phase, flux + rng.normal(0, noise, phase.size), np.full(phase.size, noise)


def _t14(rp, b, a_rs):
    inc = np.arccos(b / a_rs)
    return PERIOD / np.pi * np.arcsin(np.sqrt((1 + rp) ** 2 - b**2) / (a_rs * np.sin(inc)))


def test_recovers_a_grazing_v_shaped_transit():
    """TOI-1355 b-like: b = 0.91, Rp/Rs = 0.079, depth ~5 ppt."""
    rp, b, a_rs = 0.079, 0.91, 6.5
    phase, flux, err = _folded(rp, b, a_rs)

    fit = fit_folded_transit(phase, flux, err, PERIOD, duration=0.125)

    assert fit is not None
    assert fit.b > 0.8, "a grazing transit must not be fitted as a central one"
    true_depth = 1 - model_flux(np.array([0.0]), PERIOD, rp, b, a_rs)[0]
    assert fit.depth == pytest.approx(true_depth, rel=0.05)
    assert fit.t14 == pytest.approx(_t14(rp, b, a_rs), rel=0.05)
    assert abs(fit.dt0) < 2 / 1440


def test_recovers_a_central_flat_bottomed_transit():
    rp, b, a_rs = 0.05, 0.2, 12.0
    phase, flux, err = _folded(rp, b, a_rs, seed=1)

    fit = fit_folded_transit(phase, flux, err, PERIOD, duration=0.1)

    assert fit is not None
    assert fit.b < 0.6
    assert fit.depth == pytest.approx(
        1 - model_flux(np.array([0.0]), PERIOD, rp, b, a_rs)[0], rel=0.05
    )


def test_model_curve_spans_the_fitted_window():
    phase, flux, err = _folded(0.079, 0.91, 6.5)
    fit = fit_folded_transit(phase, flux, err, PERIOD, duration=0.125)
    assert fit.phase.size == fit.model.size > 100
    assert fit.phase.min() < -fit.t14 / 2 and fit.phase.max() > fit.t14 / 2
    assert fit.model.min() == pytest.approx(1 - fit.depth, abs=1e-4)


def test_no_fit_without_a_transit():
    rng = np.random.default_rng(2)
    phase = rng.uniform(-0.25, 0.25, 20000)
    flux = 1 + rng.normal(0, NOISE, phase.size)
    assert fit_folded_transit(phase, flux, np.full(phase.size, NOISE), PERIOD, 0.1) is None


def test_no_fit_with_too_few_points():
    phase, flux, err = _folded(0.079, 0.91, 6.5)
    keep = slice(0, 20)
    assert fit_folded_transit(phase[keep], flux[keep], err[keep], PERIOD, 0.125) is None


def test_fit_beats_a_box_on_a_grazing_transit():
    """The reason for the fit: TLS's flat-bottomed template misfits a V."""
    phase, flux, err = _folded(0.079, 0.91, 6.5)
    fit = fit_folded_transit(phase, flux, err, PERIOD, duration=0.125)
    assert fit.chi2 < fit.chi2_box


# --- the fold panel draws the fit -------------------------------------------------


def _panel_inputs():
    import lightkurve as lk

    from quicklook.tql import _TLSResult

    rp, b, a_rs = 0.079, 0.91, 6.5
    phase, flux, err = _folded(rp, b, a_rs)
    order = np.argsort(phase)
    fold_lc = lk.LightCurve(time=phase[order], flux=flux[order], flux_err=err[order])
    tls = _TLSResult(
        {
            "SDE": 18.0,
            "depth": 0.9973,  # TLS's box: too shallow
            "duration": 0.125,  # and too long
            "period": PERIOD,
            "T0": 0.0,
            "model_folded_phase": np.linspace(0, 1, 50),
            "model_folded_model": np.ones(50),
        }
    )
    fit = fit_folded_transit(phase, flux, err, PERIOD, duration=0.125)
    return fold_lc, tls, fit


def _hline_values(ax):
    return [
        line.get_ydata()[0]
        for line in ax.get_lines()
        if len(line.get_xdata()) == 2 and line.get_ydata()[0] == line.get_ydata()[1]
    ]


def test_odd_even_panel_draws_the_fit_instead_of_the_tls_box():
    import matplotlib.pyplot as pl

    from quicklook.plot import plot_odd_even_transit

    fold_lc, tls, fit = _panel_inputs()
    ax = plot_odd_even_transit(fold_lc, tls, fold_fit=fit)

    labels = [line.get_label() for line in ax.get_lines()]
    assert f"transit fit (b={fit.b:.2f})" in labels
    assert "TLS model" not in labels
    (curve,) = [line for line in ax.get_lines() if line.get_label().startswith("transit fit")]
    np.testing.assert_allclose(curve.get_xdata(), fit.phase / PERIOD)
    assert _hline_values(ax)[0] == pytest.approx(1 - fit.depth)
    vlines = sorted(
        line.get_xdata()[0]
        for line in ax.get_lines()
        if len(line.get_xdata()) == 2 and line.get_xdata()[0] == line.get_xdata()[1]
    )
    assert vlines[-1] - vlines[0] == pytest.approx(fit.t14 / PERIOD)
    pl.close(ax.figure)


def test_odd_even_panel_keeps_the_tls_model_without_a_fit():
    import matplotlib.pyplot as pl

    from quicklook.plot import plot_odd_even_transit

    fold_lc, tls, _ = _panel_inputs()
    ax = plot_odd_even_transit(fold_lc, tls)
    assert "TLS model" in [line.get_label() for line in ax.get_lines()]
    assert _hline_values(ax)[0] == pytest.approx(0.9973)
    pl.close(ax.figure)


# --- pipeline step --------------------------------------------------------------


def _ql(sde=18.0):
    import lightkurve as lk

    from quicklook.tql import TessQuickLook, _TLSResult

    rp, b, a_rs = 0.079, 0.91, 6.5
    rng = np.random.default_rng(5)
    time = np.arange(0.0, 60.0, CADENCE)
    phase = (time + PERIOD / 2) % PERIOD - PERIOD / 2
    inc = np.degrees(np.arccos(b / a_rs))
    flux = light_curve(phase, 0.0, PERIOD, rp, a_rs, inc, 0.0, 90.0, LIMB_DARKENING, "quadratic")
    flux = flux + rng.normal(0, NOISE, time.size)
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.flat_lc = lk.LightCurve(time=time, flux=flux, flux_err=np.full(time.size, NOISE))
    ql.tls_results = _TLSResult(
        {"SDE": sde, "period": PERIOD, "T0": 0.0, "duration": 0.125, "distinct_transit_count": 27}
    )
    ql._fold_at_tls_ephemeris()
    return ql


def test_pipeline_fits_the_fold_and_saves_the_shape():
    ql = _ql()
    fit = ql.run_fold_fit()

    assert fit is ql.fold_fit
    res = ql.tls_results
    assert res["fold_fit_b"] == pytest.approx(fit.b)
    assert res["fold_fit_b"] > 0.8
    assert res["fold_fit_rp_rs"] == pytest.approx(fit.rp_rs)
    assert res["fold_fit_depth"] == pytest.approx(fit.depth)
    assert res["fold_fit_t14"] == pytest.approx(fit.t14)
    assert res["fold_fit_a_rs"] == pytest.approx(fit.a_rs)
    assert res["fold_fit_delta_chi2_box"] == pytest.approx(fit.chi2_box - fit.chi2)
    assert res["duration"] == 0.125, "TLS's own values stay untouched"


def test_pipeline_skips_the_fit_without_a_periodic_signal():
    ql = _ql(sde=4.0)
    assert ql.run_fold_fit() is None
    assert ql.fold_fit is None
    assert "fold_fit_b" not in ql.tls_results


def test_summary_lists_the_fold_fit():
    ql = _ql()
    ql.run_fold_fit()
    rows = dict(ql._fold_fit_summary_rows())
    assert rows == {
        "b (fit)": f"{ql.fold_fit.b:.2f}",
        "Duration (fit)": f"{ql.fold_fit.t14 * 24:.2f} hr",
        "Depth (fit)": f"{ql.fold_fit.depth * 1e3:.2f} ppt",
    }
    # Values must fit the half-width column (no spill into Stellar Properties).
    assert max(len(v) for v in rows.values()) <= 12
