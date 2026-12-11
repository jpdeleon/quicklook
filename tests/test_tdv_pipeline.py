"""TDV search wired into TessQuickLook, the saved figure, the h5 summary and the CLI.

Offline: the pipeline object is built with ``__new__`` and a synthetic stitched light curve.
"""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

from loguru import logger
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest
import typer
from lightkurve import LightCurve
from typer.testing import CliRunner

from quicklook import h5io
from quicklook.cli.app import app
from quicklook.tdv import SectorSpan, sector_span_from_lc
from quicklook.tdv_pipeline import TDV_FIGURE_SUFFIX, TDV_FOLDS_SUFFIX
from quicklook.tql import TessQuickLook, _TLSResult
from test_tdv import NOISE, PERIOD, T0, _duration, _stitched


def _ql(db_dt=0.04, enabled=True, sde=20.0, spans=None):
    time, flux, err, stitched_spans = _stitched(db_dt)
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.target_name = "synthetic"
    ql.tdv_search = enabled
    ql.single_event_search = False
    ql.exofop_data = {}
    ql._sector_spans = tuple(stitched_spans if spans is None else spans)
    ql.flat_lc = LightCurve(time=time, flux=flux, flux_err=err)
    ql.tls_results = _TLSResult(
        {
            "SDE": sde,
            "period": PERIOD,
            "T0": T0,
            "duration": _duration(),
            "distinct_transit_count": 30,
        }
    )
    return ql


def test_disabled_search_adds_nothing():
    ql = _ql(enabled=False)
    assert ql.run_tdv_search() is None
    assert "tdv_search" not in ql.tls_results


def test_legacy_notebook_reads_result_after_running_search():
    ql = _ql(enabled=False, spans=[])
    with pytest.warns(DeprecationWarning):
        ql.precession_search = True
        ql.precession_mode = "eb"
        assert ql.resolve_precession_mode() == "eb"
        result = ql.run_precession_search()
        assert result.reason == "single sector"
        assert ql.precession_result is result
    assert ql.tls_results["tdv_mode"] == "eb"


def test_single_sector_is_skipped_with_reason():
    ql = _ql(spans=[SectorSpan(1, 0.0, 27.0)])
    result = ql.run_tdv_search()
    assert result.reason == "single sector"
    assert ql.tls_results["tdv_search"] is True
    assert ql.tls_results["tdv_candidate"] is False


def test_non_periodic_signal_is_skipped():
    ql = _ql(sde=4.0)
    result = ql.run_tdv_search()
    assert result.reason == "no periodic signal"


def test_search_stores_trend_and_per_sector_arrays():
    ql = _ql(db_dt=0.04)
    result = ql.run_tdv_search()
    r = ql.tls_results
    assert result.is_candidate and r["tdv_candidate"] is True
    assert r["tdv_db_dt"] == pytest.approx(0.04, abs=3 * r["tdv_db_dt_err"])
    assert r["tdv_sectors"].tolist() == [10, 11, 12, 13]
    assert r["tdv_b"].shape == (4,)
    assert r["tdv_a_rs_prior"] is False


def test_a_rs_prior_comes_from_stellar_parameters():
    ql = _ql()
    star = {"R_star": 1.0, "R_star_max": 1.05, "M_star": 1.0, "M_star_max": 1.1}
    with patch.object(TessQuickLook, "_stellar_prior_kwargs", return_value=star):
        ql.run_tdv_search()
    mean, sigma = ql.tdv_a_rs_prior
    assert mean == pytest.approx(215.032 * (PERIOD / 365.25) ** (2 / 3), rel=1e-3)
    assert sigma > 0
    assert ql.tls_results["tdv_a_rs_prior"] is True


def test_results_round_trip_through_h5(tmp_path):
    ql = _ql()
    ql.run_tdv_search()
    path = tmp_path / "out_tls.h5"
    h5io.save(path, dict(ql.tls_results))
    loaded = h5io.load(path)
    np.testing.assert_allclose(loaded["tdv_b"], ql.tls_results["tdv_b"])
    assert bool(loaded["tdv_candidate"]) is True


def test_saves_tdv_figure(tmp_path):
    ql = _ql()
    ql.run_tdv_search()
    paths = ql._save_tdv_figure(tmp_path / "target")
    assert paths and paths[0].name == "target" + TDV_FIGURE_SUFFIX
    assert paths[0].stat().st_size > 0


def test_candidate_saves_per_sector_folds_figure(tmp_path):
    ql = _ql()
    assert ql.run_tdv_search().is_candidate
    paths = ql._save_tdv_figure(tmp_path / "target")
    assert [p.name for p in paths] == [
        "target" + TDV_FIGURE_SUFFIX,
        "target" + TDV_FOLDS_SUFFIX,
    ]
    assert all(p.stat().st_size > 0 for p in paths)


def test_non_candidate_skips_folds_figure(tmp_path):
    ql = _ql(db_dt=0.0)
    result = ql.run_tdv_search()
    assert not result.is_candidate
    names = [p.name for p in ql._save_tdv_figure(tmp_path / "target")]
    assert names == ["target" + TDV_FIGURE_SUFFIX]


def test_overwrite_removes_stale_tdv_figures(tmp_path):
    stem = tmp_path / "target"
    candidate = _ql()
    assert candidate.run_tdv_search().is_candidate
    trend, folds = candidate._save_tdv_figure(stem)

    static = _ql(db_dt=0.0)
    static.overwrite = True
    assert not static.run_tdv_search().is_candidate
    assert static._save_tdv_figure(stem) == [trend]
    assert trend.is_file() and not folds.exists()

    with pytest.raises(FileExistsError):
        candidate._save_tdv_figure(stem)
    candidate.overwrite = True
    candidate._save_tdv_figure(stem)
    disabled = _ql(enabled=False)
    disabled.overwrite = True
    assert disabled._save_tdv_figure(stem) == []
    assert not trend.exists() and not folds.exists()


@pytest.mark.parametrize("overwrite", [True, False])
def test_legacy_figures_retired_only_on_overwrite(tmp_path, overwrite):
    stem = tmp_path / "target"
    legacy = [
        tmp_path / ("target" + suffix) for suffix in ("_precession.png", "_precession_folds.png")
    ]
    for path in legacy:
        path.touch()
    disabled = _ql(enabled=False)
    disabled.overwrite = overwrite
    assert disabled._save_tdv_figure(stem) == []
    assert [path.exists() for path in legacy] == [not overwrite] * 2


def test_no_figure_without_fits(tmp_path):
    ql = _ql(sde=4.0)
    ql.run_tdv_search()
    assert ql._save_tdv_figure(tmp_path / "target") == []


def test_sector_span_from_lc_reads_dilution_keywords():
    lc = LightCurve(time=np.arange(10.0, 20.0), flux=np.ones(10), flux_err=np.full(10, NOISE))
    lc.meta.update({"SECTOR": 42, "CROWDSAP": 0.97, "FLFRCSAP": 0.88})
    span = sector_span_from_lc(lc)
    assert (span.sector, span.tmin, span.tmax) == (42, 10.0, 19.0)
    assert (span.crowdsap, span.flfrcsap) == (0.97, 0.88)


def test_sector_span_from_lc_without_sector_is_none():
    lc = SimpleNamespace(meta={}, time=SimpleNamespace(value=np.arange(3.0)))
    assert sector_span_from_lc(lc) is None


def test_cli_exposes_tdv_flag():
    command = typer.main.get_command(app).commands["run"]
    opts = {opt for param in command.params for opt in param.opts}
    assert "--tdv-search" in opts


def test_cli_passes_tdv_flag_to_quicklook():
    with patch("quicklook.tql.TessQuickLook") as ql_cls:
        ql_cls.return_value.plot_tql.return_value = None
        result = CliRunner().invoke(
            app,
            [
                "run",
                "--name",
                "TOI-1355",
                "--sector",
                "all",
                "--exptime",
                "120",
                "--tdv-search",
                "--save",
            ],
        )
    assert ql_cls.call_args is not None, result.output
    assert ql_cls.call_args.kwargs["tdv_search"] is True


def test_record_sector_spans_tolerates_non_iterable_collection():
    ql = TessQuickLook.__new__(TessQuickLook)
    ql._record_sector_spans(object())
    assert ql._sector_spans == ()


def test_record_sector_spans_sorts_by_time():
    def lc(sector, start):
        out = LightCurve(time=np.arange(start, start + 5.0), flux=np.ones(5))
        out.meta["SECTOR"] = sector
        return out

    ql = TessQuickLook.__new__(TessQuickLook)
    ql._record_sector_spans([lc(100, 50.0), lc(99, 10.0)])
    assert [s.sector for s in ql._sector_spans] == [99, 100]


# --- web GUI ---------------------------------------------------------------------------


def test_gui_form_parses_tdv_checkbox():
    from quicklook.app.app import _job_dedup_signature, _parse_params

    on = _parse_params({"tdv_search": "on"})
    off = _parse_params({})
    assert on["tdv_search"] is True and off["tdv_search"] is False
    assert _job_dedup_signature(on) != _job_dedup_signature(off)


def test_gui_index_has_tdv_checkbox():
    from quicklook.app.app import app as flask_app

    html = flask_app.test_client().get("/").get_data(as_text=True)
    assert 'name="tdv_search"' in html


def test_gui_summary_extracts_tdv_fields():
    from quicklook.app.tls_summary import extract_fields

    ql = _ql()
    ql.run_tdv_search()
    fields = extract_fields(dict(ql.tls_results), "synthetic_s10-13_pdcsap_10c")
    assert fields["tdv_candidate"] is True
    assert fields["tdv_db_dt"] == pytest.approx(ql.tdv_result.db_dt)
    assert fields["tdv_sigma"] > 3


@pytest.mark.parametrize("drift", [0.0, 0.04])
def test_two_pass_recovers_geometry_within_sector_ttvs(drift):
    ql = _ql(db_dt=drift)
    time = ql.flat_lc.time.value
    epochs = np.rint((time - T0) / PERIOD)
    # Alternating early/late transits smear a periodic fold. Vary the amplitude
    # by sector so the amount of smearing also changes over the baseline.
    offsets = (-1.0) ** epochs * (0.009 + 0.010 * time / time.max())
    ql.flat_lc = LightCurve(time=time + offsets, flux=ql.flat_lc.flux, flux_err=ql.flat_lc.flux_err)
    ql.ttv_search = True
    ql.run_ttv_search()
    oc = ql.tls_results["ttv_oc"].copy()
    result = ql.run_tdv_search()
    assert result.is_candidate == bool(drift)
    assert result.db_dt == pytest.approx(drift, abs=3 * result.db_dt_err)
    np.testing.assert_array_equal(ql.tls_results["ttv_oc"], oc)
    fitted = dict(zip(ql.tls_results["tdv_timing_epoch"], ql.tls_results["tdv_timing_offset"]))
    for tt in ql.ttv_times:
        assert fitted[tt.epoch] == pytest.approx(np.median(offsets[epochs == tt.epoch]), abs=0.003)
    assert len(ql.ttv_times) > 20


def test_tdv_discards_timings_from_another_ephemeris():
    ql = _ql()
    ql.ttv_search = True
    ql.ttv_source = "tls"
    ql._ttv_input_ephem = (PERIOD * 2, T0, _duration())
    ql.ttv_times = (SimpleNamespace(epoch=1, tc=T0 + PERIOD + 0.01, tc_err=0.001),)
    assert all(not f.epoch_offsets for f in ql.run_tdv_search().sector_fits)


def _without_third_transit(ql):
    spans = ql._sector_spans
    time = ql.flat_lc.time.value
    flux = np.array(ql.flat_lc.flux.value, dtype=float)
    gone = (time >= spans[2].tmin) & (time <= spans[2].tmax)
    flux[gone] = 1 + np.random.default_rng(3).normal(0, NOISE, gone.sum())
    ql.flat_lc = LightCurve(time=time, flux=flux, flux_err=ql.flat_lc.flux_err.value)
    return ql


def test_excluded_sectors_are_saved_and_suggest_a_ttv_search():
    ql = _without_third_transit(_ql())
    messages = []
    sink = logger.add(messages.append, level="WARNING")
    try:
        ql.run_tdv_search()
    finally:
        logger.remove(sink)

    assert ql.tls_results["tdv_excluded_sectors"] == "12:no_transit"
    assert any("--ttv-search" in str(m) for m in messages)


def test_clean_search_excludes_nothing_and_stays_quiet():
    ql = _ql()
    messages = []
    sink = logger.add(messages.append, level="WARNING")
    try:
        ql.run_tdv_search()
    finally:
        logger.remove(sink)

    assert ql.tls_results["tdv_excluded_sectors"] == ""
    assert not any("--ttv-search" in str(m) for m in messages)


# --- linear-ephemeris refinement from the TDV mid-times -----------------------

PERIOD_OFF = 2e-5  # a TLS grid miss: ~±5 min drift over the 3-yr synthetic baseline


def _stub_tls(calls):
    """Stand-in for the narrow TLS rerun: records its window, returns a shape fit."""

    def search(self, lc, period_min=None, period_max=None, **kwargs):
        calls.append((period_min, period_max, kwargs))
        mid = 0.5 * (period_min + period_max)
        return _TLSResult(
            {
                "SDE": 3.0,  # meaningless over a tiny window; must not replace the search SDE
                "period": mid,
                "T0": T0,
                "duration": 0.11,
                "depth": 0.99,
                "model_lightcurve_time": np.array([0.0, 1.0]),
                "model_lightcurve_model": np.array([1.0, 0.99]),
            }
        )

    return search


def _ql_with_period_off():
    ql = _ql(db_dt=0.0)
    ql.tls_use_threads = None  # TLS settings the pipeline sets in __init__
    ql.use_star_priors = False
    ql.tls_results["period"] = PERIOD + PERIOD_OFF
    ql.tls_results["power"] = np.array([1.0, 20.0, 1.0])
    return ql


def test_refinement_corrects_the_tls_period_from_tdv_mid_times():
    ql = _ql_with_period_off()
    ql.run_tdv_search()
    calls = []
    with patch.object(TessQuickLook, "_tls_search", _stub_tls(calls), create=True):
        refined = ql.refine_ephemeris_from_tdv()

    assert refined is not None
    res = ql.tls_results
    assert res["period"] == pytest.approx(PERIOD, abs=2e-6)
    assert res["T0"] == pytest.approx(T0, abs=2e-3)
    assert res["period_tls"] == PERIOD + PERIOD_OFF
    assert res["T0_tls"] == T0
    assert res["ephem_refined"] is True
    assert 0 < res["period_uncertainty"] < PERIOD_OFF
    # The search periodogram and SDE stay; the transit shape comes from the rerun.
    assert res["SDE"] == 20.0
    np.testing.assert_array_equal(res["power"], [1.0, 20.0, 1.0])
    assert res["duration"] == 0.11
    np.testing.assert_array_equal(res["model_lightcurve_model"], [1.0, 0.99])
    # The rerun searched a narrow, finely sampled window around the fitted period.
    ((lo, hi, kwargs),) = calls
    assert lo < res["period"] < hi
    assert hi - lo < PERIOD_OFF
    assert kwargs["oversampling_factor"] > 3


def test_refinement_refolds_the_light_curve():
    ql = _ql_with_period_off()
    ql.run_tdv_search()
    with patch.object(TessQuickLook, "_tls_search", _stub_tls([]), create=True):
        ql.refine_ephemeris_from_tdv()
    epoch = np.round((ql.flat_lc.time.value - T0) / PERIOD)
    expected = ql.flat_lc.time.value - (ql.tls_results["T0"] + epoch * ql.tls_results["period"])
    # Compare the near-transit points the fold panel shows; at +-P/2 the wrap
    # can put a point on either side.
    folded = np.abs(ql.fold_lc.time.value)
    np.testing.assert_allclose(
        np.sort(folded[folded < 0.5]), np.sort(np.abs(expected[np.abs(expected) < 0.5])), atol=1e-6
    )


def test_refinement_is_saved_to_h5(tmp_path):
    ql = _ql_with_period_off()
    ql.run_tdv_search()
    with patch.object(TessQuickLook, "_tls_search", _stub_tls([]), create=True):
        ql.refine_ephemeris_from_tdv()
    h5io.save(tmp_path / "r.h5", dict(ql.tls_results))
    back = h5io.load(tmp_path / "r.h5")
    assert back["period_tls"] == pytest.approx(PERIOD + PERIOD_OFF)
    assert bool(back["ephem_refined"])


def test_no_refinement_without_a_tdv_search():
    ql = _ql_with_period_off()
    ql.tdv_search = False
    ql.run_tdv_search()
    assert ql.refine_ephemeris_from_tdv() is None
    assert ql.tls_results["period"] == PERIOD + PERIOD_OFF


def test_no_refinement_when_tdv_used_a_custom_ephemeris():
    ql = _ql_with_period_off()
    ql.run_tdv_search()
    ql._tdv_ephem = (PERIOD, T0, _duration())  # differs from the TLS ephemeris
    assert ql.refine_ephemeris_from_tdv() is None
    assert ql.tls_results["period"] == PERIOD + PERIOD_OFF


def test_refinement_keeps_every_key_of_a_real_tls_result():
    """TLS's own results class must survive the merge (it is not a plain dict)."""
    from transitleastsquares.results import transitleastsquaresresults

    ql = _ql_with_period_off()
    ql.tls_results = transitleastsquaresresults(**dict(ql.tls_results), periods=np.arange(3.0))
    ql.run_tdv_search()
    with patch.object(TessQuickLook, "_tls_search", _stub_tls([]), create=True):
        ql.refine_ephemeris_from_tdv()

    assert type(ql.tls_results) is transitleastsquaresresults
    np.testing.assert_array_equal(ql.tls_results.periods, np.arange(3.0))
    assert ql.tls_results.period == pytest.approx(PERIOD, abs=2e-6)
