"""TLS duration correction for epochs that fall in data gaps."""

import os

os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import pytest
from lightkurve import LightCurve
from transitleastsquares import transitleastsquares

from quicklook import tls_duration
from quicklook import tql as tql_mod
from quicklook.tls_duration import (
    RAW_DURATION_KEY,
    correct_tls_duration,
    gap_corrected_duration,
)
from quicklook.tql import TessQuickLook, _TLSResult

PERIOD, T0, DURATION, DEPTH = 5.0, 1.3, 2.0 / 24, 0.003


def _gapped_lc(seed=0):
    """Two 27 d sectors 400 d apart, 10-min cadence, a 2 h box transit."""
    rng = np.random.default_rng(seed)
    cad = 10 / 1440
    t = np.concatenate([np.arange(0, 27, cad), np.arange(427, 454, cad)])
    f = 1 + rng.normal(0, 5e-4, t.size)
    phase = ((t - T0 + PERIOD / 2) % PERIOD) - PERIOD / 2
    f[np.abs(phase) < DURATION / 2] -= DEPTH
    return t, f


@pytest.mark.unit
def test_rescales_by_epochs_with_data():
    assert gap_corrected_duration(0.01, 470, 34) == pytest.approx(0.01 * 470 / 34)


@pytest.mark.unit
@pytest.mark.parametrize(
    "counts",
    [(10, 10), (None, 5), (10, None), (np.nan, 5), (10, 0), (5, 10), ("x", 5)],
)
def test_leaves_duration_alone_without_usable_gap_counts(counts):
    assert gap_corrected_duration(0.05, *counts) == pytest.approx(0.05)


@pytest.mark.unit
@pytest.mark.parametrize(("legacy", "expected"), [(True, 0.02), (False, 0.01)])
def test_correct_tls_duration_keeps_raw_value_and_is_idempotent(monkeypatch, legacy, expected):
    monkeypatch.setattr(tls_duration, "TLS_NEEDS_GAP_CORRECTION", legacy)
    res = _TLSResult({"duration": 0.01, "transit_count": 20, "distinct_transit_count": 10})

    correct_tls_duration(res)
    correct_tls_duration(res)

    assert res[RAW_DURATION_KEY] == pytest.approx(0.01)
    assert res.duration == pytest.approx(expected)


@pytest.mark.unit
def test_correct_tls_duration_accepts_none():
    assert correct_tls_duration(None) is None


@pytest.mark.slow
def test_real_tls_returns_accurate_final_duration_across_gaps():
    t, f = _gapped_lc()
    res = transitleastsquares(t, f, np.full_like(f, 5e-4), verbose=False).power(
        period_min=4.9, period_max=5.1, use_threads=1, show_progress_bar=False
    )
    assert res.period == pytest.approx(PERIOD, rel=1e-3)
    raw = res.duration

    correct_tls_duration(res)

    assert res[RAW_DURATION_KEY] == raw
    assert res.duration == pytest.approx(DURATION, rel=0.2)


class _ScriptedTLS:
    result = None

    def __init__(self, *args, **kwargs):
        pass

    def power(self, **kwargs):
        return _ScriptedTLS.result


@pytest.mark.unit
def test_tls_search_returns_the_corrected_duration(monkeypatch):
    t, f = _gapped_lc()
    lc = LightCurve(time=t, flux=f, flux_err=np.full_like(f, 5e-4))
    monkeypatch.setattr(tls_duration, "TLS_NEEDS_GAP_CORRECTION", True)
    monkeypatch.setattr(tql_mod, "tls", _ScriptedTLS)
    _ScriptedTLS.result = _TLSResult(
        {
            "period": PERIOD,
            "SDE": 30.0,
            "duration": 0.006,
            "transit_count": 91,
            "distinct_transit_count": 11,
        }
    )
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.tls_use_threads = None
    ql.use_star_priors = False
    ql.Porb_min, ql.Porb_max = 4.9, 5.1

    res = ql._tls_search(lc)

    assert res.duration == pytest.approx(0.006 * 91 / 11)
    assert res[RAW_DURATION_KEY] == pytest.approx(0.006)


@pytest.mark.unit
def test_correct_tls_duration_ignores_non_dict_results():
    stand_in = object()
    assert correct_tls_duration(stand_in) is stand_in
