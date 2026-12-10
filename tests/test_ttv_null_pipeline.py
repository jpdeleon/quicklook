"""``--ttv-null`` wired into the TTV search and its vetting (issue #105).

Offline: the pipeline object is built with ``__new__`` and synthetic light curves.
"""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

from unittest.mock import patch

import numpy as np
import pytest
from lightkurve import LightCurve

from quicklook.tql import TessQuickLook, _TLSResult
from quicklook.ttv import trapezoid
from quicklook.ttv_null import CONTROL_PHASES, NullResult

CADENCE = 10 / 1440
PERIOD, T0, DUR, DEPTH, NOISE = 3.0, 1.0, 0.12, 3e-3, 5e-4
N_TRANSITS = 15
SINUSOID = 0.02 * np.sin(2 * np.pi * np.arange(N_TRANSITS) / 7)


def _lc(shifts, seed=1, trend=None):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, T0 + len(shifts) * PERIOD, CADENCE)
    f = 1 + rng.normal(0, NOISE, t.size)
    if trend is not None:
        f = f + trend(t)
    for k, s in enumerate(shifts):
        f -= DEPTH * trapezoid(t, T0 + k * PERIOD + s, DUR)
    return LightCurve(time=t, flux=f, flux_err=np.full_like(f, NOISE))


def _ql(shifts=SINUSOID, injections=0, method="biweight", trend=None):
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.ttv_search = True
    ql.ttv_window = None
    ql.ttv_null_injections = injections
    ql.flatten_method = method
    ql.single_event_search = False
    ql.flat_lc = ql.raw_lc = _lc(shifts, trend=trend)
    ql.exofop_data = {}
    ql.tls_results = _TLSResult(
        {
            "SDE": 20.0,
            "period": PERIOD,
            "T0": T0,
            "duration": DUR,
            "distinct_transit_count": N_TRANSITS,
            "depth_variance_ratio": 1.0,
        }
    )
    return ql


def _null(control=(0.5, 0.5, 0.5), injected=(0.4, 0.6)):
    return NullResult(1e-9, CONTROL_PHASES, control, injected, len(injected))


@pytest.mark.unit
def test_null_is_off_by_default():
    ql = _ql()
    ql.run_ttv_search()

    assert ql.tls_results["ttv_null_ran"] is False
    assert ql.ttv_null is None


@pytest.mark.unit
@pytest.mark.parametrize("method", ["biweight", "gp-joint"])
def test_real_ttv_survives_its_empirical_null(method):
    ql = _ql(injections=4, method=method)
    ql.run_ttv_search()
    r = ql.tls_results

    assert r["ttv_null_ran"] is True
    assert r["ttv_null_n_injections"] >= 3
    assert r["ttv_null_injection_reaches"] is False
    assert r["ttv_null_control_fires"] is False
    assert r["ttv_null_fap"] == pytest.approx(1 / (1 + r["ttv_null_n_injections"]))
    assert r["ttv_null_control_statistics"].shape == (len(CONTROL_PHASES),)
    np.testing.assert_allclose(r["ttv_null_control_phases"], CONTROL_PHASES)

    assert ql.vet_ttv_detection() is True


@pytest.mark.unit
def test_null_runs_only_on_a_raw_detection():
    ql = _ql(shifts=np.zeros(N_TRANSITS), injections=4)
    with patch("quicklook.ttv_pipeline.empirical_null") as null:
        ql.run_ttv_search()

    null.assert_not_called()
    assert ql.tls_results["ttv_null_ran"] is False


@pytest.mark.unit
@pytest.mark.parametrize(
    "result, reason",
    [
        (_null(control=(1e-5, 0.5, 0.5)), "off-phase control"),
        (_null(injected=(1e-12, 0.5)), "injected constant-period"),
    ],
)
def test_vetting_rejects_when_the_null_reaches_the_signal(result, reason, caplog):
    ql = _ql(injections=2)
    with patch("quicklook.ttv_pipeline.empirical_null", return_value=result):
        ql.run_ttv_search()

    from loguru import logger

    messages = []
    handle = logger.add(messages.append, format="{message}")
    try:
        vetted = ql.vet_ttv_detection()
    finally:
        logger.remove(handle)

    assert vetted is False
    assert ql.tls_results["ttv_detected_raw"] is True
    assert any(reason in m for m in messages)


@pytest.mark.unit
def test_oc_following_the_local_slope_is_rejected_with_the_null():
    # Shift each transit by an amount proportional to the local flux slope,
    # the signature of spot-driven timing shifts.
    amp, prot = 4e-3, 5.3
    tcs = T0 + np.arange(N_TRANSITS) * PERIOD
    slope = np.cos(2 * np.pi * tcs / prot)
    ql = _ql(shifts=0.02 * slope, injections=2, trend=lambda t: amp * np.sin(2 * np.pi * t / prot))
    with patch("quicklook.ttv_pipeline.empirical_null", return_value=_null()):
        ql.run_ttv_search()
    r = ql.tls_results

    assert r["ttv_oc_slope_p"] < 0.01 and abs(r["ttv_oc_slope_rho"]) > 0.7
    assert ql.vet_ttv_detection() is False


@pytest.mark.unit
def test_slope_diagnostics_do_not_change_vetting_without_the_null():
    amp, prot = 4e-3, 5.3
    tcs = T0 + np.arange(N_TRANSITS) * PERIOD
    ql = _ql(
        shifts=0.02 * np.cos(2 * np.pi * tcs / prot),
        trend=lambda t: amp * np.sin(2 * np.pi * t / prot),
    )
    ql.run_ttv_search()

    assert np.isfinite(ql.tls_results["ttv_oc_slope_p"])
    assert ql.vet_ttv_detection() is True


@pytest.mark.unit
def test_rotation_phase_pvalue_is_recorded_when_prot_is_known():
    ql = _ql(injections=2)
    ql.tls_results["Prot_gls"] = (4.1, 0.1)
    with patch("quicklook.ttv_pipeline.empirical_null", return_value=_null()):
        ql.run_ttv_search()
    ql.vet_ttv_detection()

    assert 0 <= ql.tls_results["ttv_oc_rotation_p"] <= 1


@pytest.mark.unit
def test_cli_exposes_the_option():
    from click import unstyle
    from typer.testing import CliRunner

    from quicklook.cli.app import app

    out = CliRunner().invoke(app, ["run", "--help"], env={"COLUMNS": "200"})
    assert out.exit_code == 0
    assert "--ttv-fixed-shape" in unstyle(out.output)
    assert "--ttv-null" in unstyle(out.output)  # CI forces colour codes into the help


@pytest.mark.parametrize(
    "controls,injections,vetted,status",
    [
        ((np.nan,) * 3, (np.nan,), False, "untested"),
        ((np.nan,) * 3, (0.5,), True, "tested"),
        ((np.nan, 0.5, np.nan), (), True, "tested"),
    ],
)
def test_incomplete_null_reports_coverage_and_vets(controls, injections, vetted, status):
    ql = _ql(injections=2)
    with patch("quicklook.ttv_pipeline.empirical_null", return_value=_null(controls, injections)):
        ql.run_ttv_search()
    assert ql.vet_ttv_detection() is vetted
    assert ql.tls_results["ttv_detected_raw"]
    assert ql.tls_results["ttv_null_status"] == status
    assert ql.tls_results["ttv_null_n_controls"] == sum(np.isfinite(controls))


def test_fixed_gp_shape_and_control_scores_round_trip(tmp_path):
    from quicklook import h5io

    ql = _ql(injections=3, method="gp-joint")
    ql.ttv_fixed_shape = True
    ql.run_ttv_search()
    ql.tls_results["Prot_gls"] = (4.1, 0.1)
    ql.vet_ttv_detection()
    path = tmp_path / "timing.h5"
    h5io.save(path, ql.tls_results)
    result = h5io.load(path)
    assert result["ttv_fixed_shape"]
    assert result["ttv_null_n_controls"] == 3
    assert result["ttv_null_control_methods"] == ["timing_score"] * 3
    assert not result["ttv_null_control_fires"]
    assert np.all(result["ttv_durations"] == DUR)
    assert np.ptp(result["ttv_depths"]) == 0
    assert 0 < result["ttv_depths"][0] < DEPTH * 1.1
    assert np.isnan(result["ttv_oc_depth_rho"])
    for field in ["ttv_rotation_phases", "ttv_local_slopes", "ttv_local_curvatures"]:
        assert result[field].shape == result["ttv_tcs"].shape
        assert np.all(np.isfinite(result[field]))
    assert np.isfinite(result["ttv_oc_rotation_phase_rho"])


def test_cli_forwards_fixed_shape():
    from typer.testing import CliRunner
    from quicklook.cli.app import app

    with patch("quicklook.tql.TessQuickLook") as constructor:
        result = CliRunner().invoke(
            app,
            [
                "run",
                "--name",
                "TOI-1234",
                "--ttv-search",
                "--flatten-method",
                "gp-joint",
                "--ttv-fixed-shape",
                "--save",
            ],
        )
    assert result.exit_code == 0, result.output
    assert constructor.call_args.kwargs["ttv_fixed_shape"] is True
