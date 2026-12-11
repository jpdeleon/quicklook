import pytest
import sys
import types
from pathlib import Path

import numpy as np

from quicklook import tql


def test_gpu_extra_installs_cuda_toolkit_headers():
    pyproject = (Path(__file__).parents[1] / "pyproject.toml").read_text()

    assert 'gpu = ["gputls", "cupy-cuda12x[ctk]"]' in pyproject


def test_gpu_tls_is_selected_when_cuda_device_is_visible(monkeypatch):
    sentinel = object()
    monkeypatch.setattr(tql, "_gpu_device_count", lambda: 1)
    monkeypatch.setitem(sys.modules, "gputls", types.SimpleNamespace(gtls=sentinel))

    assert tql._get_gpu_tls() is sentinel


def test_cpu_tls_is_fallback_when_no_cuda_device_is_visible(monkeypatch):
    monkeypatch.setattr(tql, "_gpu_device_count", lambda: 0)

    assert tql._get_gpu_tls() is None


def test_cpu_tls_is_fallback_when_gtls_is_not_installed(monkeypatch):
    monkeypatch.setattr(tql, "_gpu_device_count", lambda: 1)
    monkeypatch.setitem(sys.modules, "gputls", None)

    assert tql._get_gpu_tls() is None


def test_cpu_tls_is_fallback_when_gpu_detection_fails(monkeypatch):
    def fail_detection():
        raise RuntimeError("CUDA driver unavailable")

    monkeypatch.setattr(tql, "_gpu_device_count", fail_detection)

    assert tql._get_gpu_tls() is None


def test_cpu_tls_is_fallback_when_gtls_execution_fails(monkeypatch):
    cpu_result = object()

    class BrokenGTLS:
        def __init__(self, *args, **kwargs):
            pass

        def power(self, **kwargs):
            raise RuntimeError("Failed to find CUDA headers")

    class RecordingTLS:
        calls = 0

        def __init__(self, *args, **kwargs):
            RecordingTLS.calls += 1

        def power(self, **kwargs):
            return cpu_result

    monkeypatch.setattr(tql, "_get_gpu_tls", lambda: BrokenGTLS)
    monkeypatch.setattr(tql, "tls", RecordingTLS)

    values = np.linspace(0, 1, 10)
    qlook = tql.TessQuickLook.__new__(tql.TessQuickLook)
    qlook.flat_lc = types.SimpleNamespace(
        time=types.SimpleNamespace(value=values),
        flux=types.SimpleNamespace(value=np.ones(10)),
        flux_err=types.SimpleNamespace(value=np.full(10, 0.01)),
    )
    qlook.Porb_min = 0.5
    qlook.Porb_max = 10.0
    qlook.tls_use_threads = None
    qlook.use_star_priors = False
    qlook.verbose = False

    qlook.run_tls()

    assert qlook.tls_results is cpu_result
    assert RecordingTLS.calls == 1


def test_successful_gpu_run_still_computes_advanced_vetting_metrics(monkeypatch):
    """Regression test: a successful GTLS run used to ``return`` before
    ``compute_advanced_vetting_metrics()`` ran, so GPU-path candidates
    shipped with no odd-even/secondary/duration vetting metrics at all.
    """

    class WorkingGTLS:
        def __init__(self, *args, **kwargs):
            pass

        def power(self, **kwargs):
            return types.SimpleNamespace(
                depth=0.01,
                periods=np.array([1.0, 2.0, 3.0]),
                power=np.array([0.1, 1.0, 0.1]),
                period=2.0,
                duration=0.1,
                T0=0.5,
                SDE=8.0,
            )

        def showFit(self):
            return [1.0, 0.99], [0.0, 0.5], [1.0, 0.99]

    monkeypatch.setattr(tql, "_get_gpu_tls", lambda: WorkingGTLS)

    values = np.linspace(0, 1, 10)
    qlook = tql.TessQuickLook.__new__(tql.TessQuickLook)
    qlook.flat_lc = types.SimpleNamespace(
        time=types.SimpleNamespace(value=values),
        flux=types.SimpleNamespace(value=np.ones(10)),
        flux_err=types.SimpleNamespace(value=np.full(10, 0.01)),
    )
    qlook.Porb_min = 0.5
    qlook.Porb_max = 10.0
    qlook.tls_use_threads = None
    qlook.use_star_priors = False
    qlook.verbose = False

    qlook.run_tls()

    assert "depth_variance_ratio" in qlook.tls_results
    assert "duration_consistency_ratio" in qlook.tls_results
    assert "secondary_sde" in qlook.tls_results


def test_gtls_result_is_adapted_to_tls_conventions():
    result = types.SimpleNamespace(
        depth=0.01,
        periods=np.array([1.0, 2.0, 3.0]),
        power=np.array([0.1, 1.0, 0.1]),
        period=2.0,
        duration=0.1,
        T0=0.5,
        SDE=8.0,
    )

    class Model:
        def showFit(self):
            return [1.0, 0.99], [0.0, 0.5], [1.0, 0.99]

    adapted = tql._adapt_gtls_result(result, Model())

    assert adapted.depth_fraction == 0.01
    assert adapted.depth == 0.01
    assert adapted["rp_rs"] == 0.1
    assert adapted.period_uncertainty == 1.0
    np.testing.assert_array_equal(adapted.model_folded_phase, [0.0, 0.5])


def test_depth_conventions_survive_hdf5(tmp_path):
    from quicklook import h5io
    from quicklook.app.tls_summary import extract_fields

    for data in (
        {"depth": 0.99, "depth_fraction": 0.01},
        {"depth": 0.01, "depth_fraction": 0.01},
        {"depth": 0.01, "depth_ppt": 10.0},
        {"depth": 0.99},
        {"depth": 0.01},  # GPU result saved before depth_fraction existed
    ):
        path = tmp_path / "result.h5"
        h5io.save(path, data)
        assert extract_fields(h5io.load(path), path.stem)["depth_ppt"] == pytest.approx(10)


def test_injection_recovery_uses_fractional_loss(monkeypatch):
    from quicklook import inject

    result = types.SimpleNamespace(depth=0.99, duration=0.1, SDE=15)
    model = types.SimpleNamespace(power=lambda **kwargs: result)
    monkeypatch.setattr(inject, "transitleastsquares", lambda *args: model)
    monkeypatch.setattr(inject, "flatten", lambda t, f, **kwargs: (f, None))
    time = np.linspace(0, 3, 100)
    recovered = inject.evaluate_window(
        time, np.ones_like(time), 1, inject.InjectionParams(0, 1, 0.1, 0.01)
    )
    assert recovered.depth_ratio == pytest.approx(1)


def test_cpu_adapter_stores_fraction_for_deep_eclipse(monkeypatch):
    ql = object.__new__(tql.TessQuickLook)
    monkeypatch.setattr(ql, "_tls_power_search", lambda *a, **kw: {"depth": 0.3})
    result = ql._tls_search(None)
    assert result["depth"] == 0.3
    assert tql._get_frac_depth(result) == pytest.approx(0.7)


@pytest.mark.parametrize("depth", [0.99, 0.01, 10.0, 0.3])
def test_summary_and_plots_read_legacy_depth_alike(depth):
    from quicklook.plot import _get_frac_depth
    from quicklook.tls_depth import result_depth_ppt

    assert result_depth_ppt({"depth": depth}) == pytest.approx(
        _get_frac_depth({"depth": depth}) * 1e3
    )


def test_iterative_rows_carry_fractional_depth():
    ql = object.__new__(tql.TessQuickLook)
    ql.iterative_tls_results = [tql._TLSResult({"depth": 0.3, "depth_fraction": 0.7})]
    (row,) = ql._summarize_iterative_candidates()
    assert row["depth"] == 0.3
    assert row["depth_fraction"] == 0.7
