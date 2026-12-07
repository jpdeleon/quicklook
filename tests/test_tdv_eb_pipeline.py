"""EB TDV branch wired into TessQuickLook, the figure, h5 summary, CLI and GUI.

Offline: the pipeline object is built with ``__new__`` and a synthetic stitched EB.
"""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

from unittest.mock import patch

import numpy as np
import pytest
from lightkurve import LightCurve
from typer.testing import CliRunner

from quicklook import h5io
from quicklook.cli.app import app
from quicklook.tdv import TdvResult
from quicklook.tdv_eb import EBTdvResult
from quicklook.tdv_pipeline import TDV_FIGURE_SUFFIX, is_eclipsing_binary_otype
from quicklook.tql import TessQuickLook, _TLSResult
from test_tdv_eb import PERIOD, T0, _duration, _stitched


def _ql(di_dt=1.0, mode="eb", otype=None):
    time, flux, err, spans = _stitched(di_dt)
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.target_name = "synthetic EB"
    ql.tdv_search = True
    ql.tdv_mode = mode
    ql.simbad_obj_type = otype
    ql.single_event_search = False
    ql.exofop_data = {}
    ql._sector_spans = tuple(spans)
    ql.flat_lc = LightCurve(time=time, flux=flux, flux_err=err)
    ql.tls_results = _TLSResult(
        {
            "SDE": 30.0,
            "period": PERIOD,
            "T0": T0,
            "duration": _duration(),
            "distinct_transit_count": 25,
        }
    )
    return ql


@pytest.mark.parametrize(
    "otype, expected",
    [
        ("EclBin", True),
        ("Eclipsing Binary", True),
        ("Eclipsing Binary of Algol type", True),
        ("EB*", True),
        ("Star showing Eclipses by its Planet", False),
        ("Star", False),
        (None, False),
    ],
)
def test_eclipsing_binary_otype(otype, expected):
    assert is_eclipsing_binary_otype(otype) is expected


def test_auto_mode_uses_simbad_type():
    assert _ql(mode="auto", otype="EclBin").resolve_tdv_mode() == "eb"
    assert _ql(mode="auto", otype="Star").resolve_tdv_mode() == "planet"
    assert _ql(mode="planet", otype="EclBin").resolve_tdv_mode() == "planet"


def test_unknown_mode_raises():
    with pytest.raises(ValueError):
        _ql(mode="triple").resolve_tdv_mode()


def test_eb_search_stores_inclination_trend_and_binary():
    ql = _ql()
    result = ql.run_tdv_search()
    r = ql.tls_results
    assert isinstance(result, EBTdvResult)
    assert result.is_candidate and r["tdv_candidate"] is True
    assert r["tdv_mode"] == "eb"
    assert r["tdv_di_dt"] == pytest.approx(1.0, abs=3 * r["tdv_di_dt_err"] + 0.05)
    assert r["tdv_db_dt"] < 0
    assert r["tdv_inc"].shape == (4,)
    assert r["tdv_has_secondary"].tolist() == [1.0] * 4
    assert 0 < r["tdv_eb_k"] < 3
    assert "tdv_a_rs_prior" not in r


def test_planet_mode_keeps_planet_branch():
    ql = _ql(mode="planet")
    assert isinstance(ql.run_tdv_search(), TdvResult)
    assert ql.tls_results["tdv_mode"] == "planet"


def test_eb_results_round_trip_through_h5(tmp_path):
    ql = _ql()
    ql.run_tdv_search()
    path = tmp_path / "eb_tls.h5"
    h5io.save(path, dict(ql.tls_results))
    loaded = h5io.load(path)
    np.testing.assert_allclose(loaded["tdv_inc"], ql.tls_results["tdv_inc"])
    assert str(loaded["tdv_mode"]) == "eb"


def test_saves_eb_tdv_figure(tmp_path):
    ql = _ql()
    ql.run_tdv_search()
    paths = ql._save_tdv_figure(tmp_path / "eb")
    assert paths and paths[0].name == "eb" + TDV_FIGURE_SUFFIX
    assert paths[0].stat().st_size > 0


def test_cli_passes_tdv_mode():
    with patch("quicklook.tql.TessQuickLook") as ql_cls:
        ql_cls.return_value.plot_tql.return_value = None
        result = CliRunner().invoke(
            app,
            ["run", "--name", "V907 Sco", "--sector", "all", "--exptime", "120",
             "--tdv-search", "--tdv-mode", "EB", "--save"],
        )  # fmt: skip
    assert ql_cls.call_args is not None, result.output
    assert ql_cls.call_args.kwargs["tdv_mode"] == "eb"


def test_cli_rejects_unknown_tdv_mode():
    result = CliRunner().invoke(app, ["run", "--name", "X", "--tdv-mode", "triple"])
    assert result.exit_code != 0
    assert "tdv_mode" in result.output


def test_gui_form_parses_tdv_mode():
    from quicklook.app.app import _job_dedup_signature, _parse_params

    eb = _parse_params({"tdv_search": "on", "tdv_mode": "EB"})
    planet = _parse_params({"tdv_search": "on", "tdv_mode": "planet"})
    assert eb["tdv_mode"] == "eb"
    assert _parse_params({"tdv_mode": "bogus"})["tdv_mode"] == "auto"
    assert _job_dedup_signature(eb) != _job_dedup_signature(planet)


def test_gui_index_has_tdv_mode_select():
    from quicklook.app.app import app as flask_app

    html = flask_app.test_client().get("/").get_data(as_text=True)
    assert 'name="tdv_mode"' in html


def test_gui_summary_extracts_eb_fields():
    from quicklook.app.tls_summary import extract_fields

    ql = _ql()
    ql.run_tdv_search()
    fields = extract_fields(dict(ql.tls_results), "synthetic_s20-23_pdcsap_10c")
    assert fields["tdv_mode"] == "eb"
    assert fields["tdv_di_dt"] == pytest.approx(ql.tdv_result.di_dt)
    assert fields["tdv_candidate"] is True


@pytest.mark.parametrize("reason", ["single sector", "no periodic signal"])
def test_skipped_auto_eb_preserves_mode(reason):
    ql = _ql(mode="auto", otype="EclBin")
    if reason == "single sector":
        ql._sector_spans = ql._sector_spans[:1]
    else:
        ql.tls_results["SDE"] = 0.0
    result = ql.run_tdv_search()
    assert isinstance(result, EBTdvResult)
    assert result.reason == reason
    assert ql.tls_results["tdv_mode"] == "eb"
