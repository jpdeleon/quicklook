"""Optional MonoTools period posteriors (#42, step 4).

MonoTools itself is not a dependency; a stub module stands in for it and
records the calls the adapter makes.
"""

import sys
import types
from unittest.mock import patch

import numpy as np
import pytest
from lightkurve import LightCurve

from quicklook.monotools_adapter import (
    MonoToolsUnavailable,
    build_planet_dict,
    run_monotools,
    summarise_posterior,
)
from quicklook.single_event import SingleEvent


def _event(t0, depth=4e-3, duration=0.25):
    return SingleEvent(t0, duration, depth, 30.0, 200.0, 150.0, 5.0, 200)


class _Duo:
    first, second = _event(10.0), _event(710.0, depth=4.4e-3, duration=0.27)


# --- pure helpers -----------------------------------------------------------------------


def test_planet_dict_for_mono_and_duo():
    mono = build_planet_dict("mono", (_event(12.0),))
    assert mono["tcen"] == 12.0 and mono["tdur"] == 0.25 and mono["depth"] == 4e-3
    duo = build_planet_dict("duo", (), _Duo())
    assert (duo["tcen"], duo["tcen_2"]) == (10.0, 710.0)
    assert duo["tdur"] == pytest.approx(0.26) and duo["depth"] == pytest.approx(4.2e-3)


@pytest.mark.parametrize(
    "cls, events, duo", [("periodic", (), None), ("mono", (), None), ("duo", (), None)]
)
def test_planet_dict_rejects_unusable_input(cls, events, duo):
    with pytest.raises(ValueError):
        build_planet_dict(cls, events, duo)


def test_posterior_summary_weights_aliases():
    # Two aliases (100 d and 50 d); the first carries 80% of the weight.
    n_chain, n_draw = 2, 200
    rng = np.random.default_rng(0)
    per = np.stack(
        [100 + rng.normal(0, 0.1, (n_chain, n_draw)), 50 + rng.normal(0, 0.05, (n_chain, n_draw))],
        axis=-1,
    )
    logw = np.broadcast_to(np.log([0.8, 0.2]) + 7.0, per.shape)  # unnormalised is fine
    post = summarise_posterior(per, logw)
    assert np.allclose(post.alias_probs, [0.8, 0.2])
    assert np.allclose(post.alias_periods, [100, 50], atol=0.05)
    assert post.median == pytest.approx(100, abs=0.5)
    assert post.lower == pytest.approx(50, abs=0.5)  # 16th percentile falls in the 20% alias
    results = post.as_results()
    assert set(results) >= {"monotools_p_median", "monotools_alias_probs"}


def test_posterior_summary_rejects_bad_shapes():
    with pytest.raises(ValueError):
        summarise_posterior(np.ones((2, 3)), np.ones((2, 3)))


# --- MonoTools calls (stubbed) ------------------------------------------------------


def _stub_monotools(calls):
    class _LC:
        def load_lc(self, *args, **kwargs):
            calls.append(("load_lc", kwargs))

    class _MultiLC:
        def __init__(self, tic, mission, **kwargs):
            self.all_ids = {"tess": {"id": tic}}
            calls.append(("multilc", tic, mission, kwargs))

        def stack(self, lcs):
            calls.append(("stack", len(lcs)))

    class _Posterior(dict):
        pass

    class _Model:
        def __init__(self, tic, mission, lc=None, savefileloc=None):
            calls.append(("monoModel", tic, mission))

        def init_starpars(self, **kwargs):
            calls.append(("init_starpars", kwargs))

        def add_mono(self, pl, name):
            calls.append(("add_mono", pl, name))

        def add_duo(self, pl, name):
            calls.append(("add_duo", pl, name))

        def init_model(self):
            calls.append(("init_model",))

        def sample_model(self, **kwargs):
            calls.append(("sample_model", kwargs))
            assert kwargs["overwrite"] is True
            self.trace = types.SimpleNamespace(posterior=_Posterior())

        def assess_period_from_posterior(self):
            calls.append(("assess_period_from_posterior",))
            shape = (1, 50, 2)
            per = np.broadcast_to(np.array([700.0, 350.0]), shape)
            logp = np.broadcast_to(np.log([0.3, 0.7]), shape)
            post = _Posterior()
            post["per_00"] = types.SimpleNamespace(values=per)
            post["logprob_marg_00"] = types.SimpleNamespace(values=logp)
            self.trace = types.SimpleNamespace(posterior=post)

    pkg = types.ModuleType("MonoTools")
    pkg.fit = types.SimpleNamespace(monoModel=_Model)
    pkg.lightcurve = types.SimpleNamespace(lc=_LC, multilc=_MultiLC)
    return {"MonoTools": pkg}


def test_run_monotools_makes_the_documented_calls():
    calls = []
    t = np.linspace(0, 27, 100)
    with patch.dict(sys.modules, _stub_monotools(calls)):
        post = run_monotools(
            123,
            t,
            np.ones_like(t),
            np.full_like(t, 1e-3),
            build_planet_dict("duo", (), _Duo()),
            "duo",
            rho_star=0.8,
        )
    names = [c[0] for c in calls]
    assert names == [
        "load_lc",
        "multilc",
        "stack",
        "monoModel",
        "init_starpars",
        "add_duo",
        "init_model",
        "sample_model",
        "assess_period_from_posterior",
    ]
    assert calls[0][1]["flx_system"] == "norm1"
    assert calls[1][3] == {"load": False, "do_search": False}
    assert calls[4][1]["rhostar"][0] == 0.8
    assert np.allclose(post.alias_probs, [0.3, 0.7])
    assert post.median == pytest.approx(350.0)


def test_missing_monotools_raises_a_clear_error():
    with patch.dict(sys.modules, {"MonoTools": None}):
        with pytest.raises(MonoToolsUnavailable, match="--monotools"):
            run_monotools(1, [0.0], [1.0], [1e-3], {}, "mono")


# --- pipeline wiring ------------------------------------------------------------------


def _ql(monotools=True):
    from quicklook.tql import TessQuickLook, _TLSResult

    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.monotools = monotools
    ql.ticid = 123
    ql.outdir = None
    ql.exofop_data = {}
    t = np.arange(0, 27, 0.01)
    ql.raw_lc = LightCurve(time=t, flux=np.ones_like(t), flux_err=np.full_like(t, 1e-3))
    ql.tls_results = _TLSResult({})
    ql.event_class = "mono"
    ql.unexplained_events = (_event(12.0),)
    ql.duo = None
    return ql


def test_pipeline_stores_posterior_when_monotools_runs():
    ql = _ql()
    with patch.dict(sys.modules, _stub_monotools([])):
        ql.run_monotools_posterior()
    assert ql.tls_results["monotools_status"] == "ok"
    assert ql.tls_results["monotools_p_median"] == pytest.approx(350.0)


def test_pipeline_reports_unavailable_and_failed_without_raising():
    ql = _ql()
    with patch.dict(sys.modules, {"MonoTools": None}):
        ql.run_monotools_posterior()
    assert ql.tls_results["monotools_status"] == "unavailable"
    ql = _ql()
    with patch("quicklook.monotools_adapter.run_monotools", side_effect=RuntimeError("boom")):
        ql.run_monotools_posterior()
    assert ql.tls_results["monotools_status"] == "failed"


def test_pipeline_skips_periodic_targets_and_when_disabled():
    ql = _ql()
    ql.event_class = "periodic"
    ql.run_monotools_posterior()
    assert ql.tls_results["monotools_status"] == "skipped"
    ql = _ql(monotools=False)
    assert ql.run_monotools_posterior() is None
    assert "monotools_status" not in ql.tls_results


@pytest.mark.parametrize("flag, expected", [([], False), (["--monotools"], True)])
def test_cli_passes_monotools(flag, expected):
    from typer.testing import CliRunner

    from quicklook.cli.app import app

    with patch("quicklook.tql.TessQuickLook") as ql:
        CliRunner().invoke(app, ["run", "--name", "TOI-1234", "--sector", "5", "--save"] + flag)
    assert ql.call_args.kwargs["monotools"] is expected


def test_external_python_reports_unavailable(tmp_path, monkeypatch):
    (tmp_path / "MonoTools.py").write_text("raise ImportError('unavailable in worker')")
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    monkeypatch.setenv("QUICKLOOK_MONOTOOLS_PYTHON", sys.executable)
    with pytest.raises(MonoToolsUnavailable):
        run_monotools(123, [1, 2], [1, 1], [0.01, 0.01], {}, "mono")
