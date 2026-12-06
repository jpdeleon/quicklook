"""Spot and facula crossings as a source of false TTVs (#42, step 6)."""

import numpy as np
import pytest
from lightkurve import LightCurve

from quicklook.tql import TessQuickLook, _TLSResult
from quicklook.ttv import (
    anomalous_epochs,
    fit_transit_times,
    in_transit_anomaly,
    trapezoid,
    ttv_statistics,
)

PERIOD, T0, DUR, DEPTH, NOISE = 3.0, 1.0, 0.12, 3e-3, 4e-4
CADENCE = 2 / 1440
N = 15
SPOTTED = (2, 5, 8, 11, 13)


def _lc(spots=(), amp=1.0, width=0.015, offset=0.03, ttv=0.0, seed=1, sign=1):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, T0 + N * PERIOD, CADENCE)
    f = 1 + rng.normal(0, NOISE, t.size)
    for k in range(N):
        f -= DEPTH * trapezoid(t, T0 + k * PERIOD + ttv * np.sin(k), DUR)
    for k in spots:
        tc = T0 + k * PERIOD
        bump = np.exp(-0.5 * ((t - (tc - offset)) / width) ** 2) * (np.abs(t - tc) < DUR / 2)
        f += sign * amp * DEPTH * bump  # + spot (brighter), - facula (darker)
    return t, f


def test_clean_transits_have_no_anomaly():
    t, f = _lc()
    times = fit_transit_times(t, f, PERIOD, T0, DUR)
    snrs, flagged = anomalous_epochs(t, f, times)
    assert flagged == []
    assert np.nanmax(snrs) < 4


@pytest.mark.parametrize("sign", [1, -1], ids=["spot", "facula"])
def test_crossings_are_flagged_per_transit(sign):
    t, f = _lc(SPOTTED, amp=0.8, width=0.012, sign=sign)
    times = fit_transit_times(t, f, PERIOD, T0, DUR)
    _, flagged = anomalous_epochs(t, f, times)
    assert set(flagged) == set(SPOTTED)


def test_anomaly_is_nan_without_enough_data():
    from quicklook.ttv import TransitTime

    t = np.arange(0.0, 0.05, CADENCE)
    tt = TransitTime(0, 0.02, 1e-3, DUR, DEPTH, 10.0)
    assert np.isnan(in_transit_anomaly(t, np.ones_like(t), tt))


def _ql(t, f):
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.ttv_search = True
    ql.ttv_window = None
    ql.single_event_search = False
    ql.flat_lc = ql.raw_lc = LightCurve(time=t, flux=f, flux_err=np.full_like(f, NOISE))
    ql.exofop_data = {}
    ql.tls_results = _TLSResult(
        {
            "SDE": 30.0,
            "period": PERIOD,
            "T0": T0,
            "duration": DUR,
            "distinct_transit_count": N,
            "depth_variance_ratio": 1.0,
        }
    )
    return ql


def test_spot_driven_ttv_is_vetoed():
    t, f = _lc(SPOTTED)
    assert ttv_statistics(fit_transit_times(t, f, PERIOD, T0, DUR)).detected
    ql = _ql(t, f)
    ql.run_ttv_search()
    assert ql.vet_ttv_detection() is False
    r = ql.tls_results
    assert r["ttv_detected_raw"] is True
    assert r["ttv_spot_crossing"] is True
    assert r["ttv_n_anomalous"] == len(SPOTTED)
    assert len(r["ttv_anomaly_snrs"]) == r["n_ttv_transits"]


def test_real_ttv_is_not_vetoed():
    t, f = _lc(ttv=0.01)
    ql = _ql(t, f)
    ql.run_ttv_search()
    assert ql.vet_ttv_detection() is True
    assert ql.tls_results["ttv_spot_crossing"] is None
    assert ql.tls_results["ttv_n_anomalous"] == 0
