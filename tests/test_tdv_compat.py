"""Pre-rename names of the TDV search (#102) keep working, with a deprecation notice."""

import importlib
import sys
import warnings

import pytest
import typer
from click import unstyle
from typer.testing import CliRunner

from quicklook.cli.app import app
from quicklook.tdv_compat import merge_deprecated_tdv_options

LEGACY_MODULES = {
    "quicklook.precession": (
        "quicklook.tdv",
        {
            "search_precession": "search_tdv",
            "assess_precession": "assess_tdv",
            "fit_precession_model": "fit_tdv_model",
            "PrecessionResult": "TdvResult",
            "PrecessionModels": "TdvModels",
            "SectorSpan": "SectorSpan",
            "a_rs_from_star": "a_rs_from_star",
            "_make_models": "_make_models",
        },
    ),
    "quicklook.precession_eb": (
        "quicklook.tdv_eb",
        {
            "search_eb_precession": "search_eb_tdv",
            "assess_eb_precession": "assess_eb_tdv",
            "EBPrecessionResult": "EBTdvResult",
            "nodal_precession_period": "nodal_precession_period",
        },
    ),
    "quicklook.precession_pipeline": (
        "quicklook.tdv_pipeline",
        {
            "PrecessionMixin": "TdvMixin",
            "PRECESSION_MODES": "TDV_MODES",
            "PRECESSION_FIGURE_SUFFIX": "TDV_FIGURE_SUFFIX",
            "PRECESSION_FOLDS_SUFFIX": "TDV_FOLDS_SUFFIX",
            "AnyPrecessionResult": "AnyTdvResult",
        },
    ),
    "quicklook.precession_quality": ("quicklook.tdv_quality", {"sector_quality": "sector_quality"}),
    "quicklook.plot_precession": (
        "quicklook.plot_tdv",
        {"plot_precession": "plot_tdv", "plot_eb_precession": "plot_eb_tdv"},
    ),
}

runner = CliRunner()


def _fresh_import(name):
    sys.modules.pop(name, None)
    return importlib.import_module(name)


@pytest.mark.parametrize("old_name", sorted(LEGACY_MODULES))
def test_legacy_module_import_warns(old_name):
    new_name = LEGACY_MODULES[old_name][0]

    with pytest.warns(DeprecationWarning, match=new_name.replace(".", r"\.")):
        _fresh_import(old_name)


@pytest.mark.parametrize("old_name", sorted(LEGACY_MODULES))
def test_legacy_module_resolves_old_and_new_names(old_name):
    new_name, aliases = LEGACY_MODULES[old_name]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        legacy = _fresh_import(old_name)
    target = importlib.import_module(new_name)

    for old_attr, new_attr in aliases.items():
        assert getattr(legacy, old_attr) is getattr(target, new_attr)
        assert getattr(legacy, new_attr) is getattr(target, new_attr)


def test_legacy_module_raises_attribute_error_for_unknown_names():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        legacy = _fresh_import("quicklook.precession")

    with pytest.raises(AttributeError, match="no_such_name"):
        legacy.no_such_name  # noqa: B018


def test_from_import_of_old_name_works():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        sys.modules.pop("quicklook.precession", None)
        from quicklook.precession import PrecessionResult, search_precession
    from quicklook.tdv import TdvResult, search_tdv

    assert search_precession is search_tdv
    assert PrecessionResult is TdvResult


@pytest.mark.parametrize(
    ("args", "expected"),
    [
        ((False, "auto", False, None), (False, "auto", ())),
        ((True, "planet", False, None), (True, "planet", ())),
        ((False, "auto", True, None), (True, "auto", ("precession_search",))),
        ((False, None, False, "eb"), (False, "eb", ("precession_mode",))),
        ((True, "eb", True, "eb"), (True, "eb", ("precession_search", "precession_mode"))),
    ],
)
def test_merge_deprecated_tdv_options(args, expected):
    assert merge_deprecated_tdv_options(*args) == expected


def test_merge_deprecated_tdv_options_rejects_conflicting_modes():
    with pytest.raises(ValueError, match="tdv_mode"):
        merge_deprecated_tdv_options(False, "planet", False, "eb")


def _run_cli(monkeypatch, extra):
    import quicklook.tql as tql_mod

    calls = {}

    class FakeQuickLook:
        def __init__(self, **kwargs):
            calls.update(kwargs)

        def plot_tql(self):
            return None

    monkeypatch.setattr(tql_mod, "TessQuickLook", FakeQuickLook)
    monkeypatch.delenv("DISPLAY", raising=False)
    args = ["run", "--name", "TOI-1355", "--sector", "all", "--exptime", "120", *extra]
    return runner.invoke(app, args), calls


def test_cli_precession_search_alias_maps_to_tdv_search(monkeypatch):
    result, calls = _run_cli(monkeypatch, ["--precession-search", "--save"])

    assert result.exit_code == 0, result.output
    assert calls["tdv_search"] is True
    assert "precession_search" not in calls
    assert "--precession-search is deprecated" in unstyle(result.output)


def test_cli_precession_mode_alias_maps_to_tdv_mode(monkeypatch):
    result, calls = _run_cli(monkeypatch, ["--tdv-search", "--precession-mode", "EB", "--save"])

    assert result.exit_code == 0, result.output
    assert calls["tdv_mode"] == "eb"
    assert "--precession-mode is deprecated" in unstyle(result.output)


@pytest.mark.parametrize("mode", ["auto", "planet"])
def test_cli_rejects_conflicting_tdv_and_precession_modes(monkeypatch, mode):
    result, calls = _run_cli(
        monkeypatch, ["--tdv-mode", mode, "--precession-mode", "eb", "--save"]
    )

    assert result.exit_code == 2, result.output
    assert not calls


def test_cli_rejects_unknown_precession_mode(monkeypatch):
    result, calls = _run_cli(monkeypatch, ["--precession-mode", "triple", "--save"])

    assert result.exit_code == 2, result.output
    assert not calls


def test_cli_hides_deprecated_flags():
    command = typer.main.get_command(app).commands["run"]
    hidden = {opt for param in command.params if param.hidden for opt in param.opts}

    assert {"--precession-search", "--precession-mode"} <= hidden


def test_gp_joint_rejects_precession_search_alias(monkeypatch):
    result, calls = _run_cli(
        monkeypatch, ["--flatten-method", "gp-joint", "--precession-search", "--save"]
    )

    assert result.exit_code == 2, result.output
    assert "--precession-search" in unstyle(result.output)
    assert not calls


def test_tessquicklook_precession_search_kwarg_warns_and_maps():
    """The legacy kwarg reaches the gp-joint guard, which runs before any download."""
    from quicklook.exceptions import InvalidInputError
    from quicklook.tql import TessQuickLook

    with pytest.warns(DeprecationWarning, match="tdv_search"):
        with pytest.raises(InvalidInputError, match="tdv_search"):
            TessQuickLook("TOI-1355", flatten_method="gp-joint", precession_search=True)


@pytest.mark.parametrize("mode", ["auto", "planet"])
def test_tessquicklook_rejects_conflicting_modes(mode):
    from quicklook.exceptions import InvalidInputError
    from quicklook.tql import TessQuickLook

    with pytest.warns(DeprecationWarning, match="tdv_mode"):
        with pytest.raises(InvalidInputError, match="conflicts"):
            TessQuickLook("TOI-1355", tdv_mode=mode, precession_mode="eb")


@pytest.mark.parametrize("prefix", ["tdv_", "precession_"])
def test_summary_reads_tdv_and_pre_rename_h5_keys(prefix):
    from quicklook.app.tls_summary import extract_fields

    data = {f"{prefix}db_dt": 0.02, f"{prefix}candidate": True, f"{prefix}mode": "planet"}

    fields = extract_fields(data, "TOI-1355_s57_pdcsap_tls")

    assert fields["tdv_db_dt"] == pytest.approx(0.02)
    assert fields["tdv_candidate"] is True
    assert fields["tdv_mode"] == "planet"
    assert fields["tdv_sigma"] is None


def test_summary_prefers_tdv_keys_over_pre_rename_keys():
    from quicklook.app.tls_summary import extract_fields

    fields = extract_fields({"tdv_db_dt": 0.03, "precession_db_dt": 0.01}, "X_tls")

    assert fields["tdv_db_dt"] == pytest.approx(0.03)
