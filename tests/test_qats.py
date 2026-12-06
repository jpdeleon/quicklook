"""Quasi-periodic automated transit search (#42, step 5; Carter & Agol 2013)."""

import numpy as np
import pytest
from lightkurve import LightCurve

from quicklook.qats import _best_sequence, covered_epoch_count, qats
from quicklook.ttv import default_delta, fit_transit_times, trapezoid

P, T0, DUR, CAD, N = 3.0, 1.0, 0.12, 2 / 1440, 15
SHIFTS = 0.05 * np.sin(2 * np.pi * np.arange(N) / 7)  # +-72 min
DELTA = default_delta(P, DUR)


def _lc(depth, noise=1.5e-3, seed=3, shifts=SHIFTS):
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, T0 + N * P - 1, CAD)
    f = 1 + rng.normal(0, noise, t.size)
    for k in range(N):
        f -= depth * trapezoid(t, T0 + k * P + shifts[k], DUR)
    return t, f


def _errors_hours(times):
    true = T0 + np.arange(N) * P + SHIFTS
    return np.array([np.min(np.abs(true - x)) * 24 for x in times])


def test_best_sequence_respects_spacing_and_boundaries():
    d = np.zeros(40)
    d[[3, 13, 22, 33]] = 5.0  # spacings 10, 9, 11
    total, path = _best_sequence(d, 4, 9, 11)
    assert path == [3, 13, 22, 33] and total == pytest.approx(20.0)
    total, path = _best_sequence(d, 4, 10, 10)  # too strict for 9 and 11
    assert total < 20.0


def test_qats_recovers_ttv_transits_too_shallow_to_fit_one_by_one():
    t, f = _lc(4e-4)
    assert len(fit_transit_times(t, f, P, T0, DUR, DELTA)) < N / 2
    res = qats(t, f, DUR, P - DELTA, P + DELTA)
    assert res.n_transits == N
    err = _errors_hours(res.times)
    assert np.median(err) < 0.5  # TTV amplitude is 1.2 h
    assert (err > 1.0).sum() <= 2


def test_qats_snr_grows_with_depth():
    weak = qats(*_lc(3e-4), DUR, P - DELTA, P + DELTA)
    strong = qats(*_lc(8e-4), DUR, P - DELTA, P + DELTA)
    assert strong.snr > weak.snr


def test_qats_rejects_bad_arguments():
    with pytest.raises(ValueError):
        qats(np.arange(10.0), np.ones(10), DUR, 3.0, 2.0)


def test_covered_epoch_count_skips_gaps():
    t = np.arange(0.0, 30.0, CAD)
    t = t[(t < 9.5) | (t > 13.5)]  # removes epochs at 10 and 13
    assert covered_epoch_count(t, P, T0, DUR) == 8


def _ql(t, f):
    from quicklook.tql import TessQuickLook, _TLSResult

    ql = TessQuickLook.__new__(TessQuickLook)
    ql.verbose = False
    ql.ttv_search = True
    ql.ttv_window = None
    ql.single_event_search = False
    ql.flat_lc = ql.raw_lc = LightCurve(time=t, flux=f, flux_err=np.full_like(f, 1.5e-3))
    ql.exofop_data = {}
    ql.tls_results = _TLSResult(
        {
            "SDE": 12.0,
            "period": P,
            "T0": T0,
            "duration": DUR,
            "distinct_transit_count": N,
            "depth_variance_ratio": 1.0,
        }
    )
    return ql


def test_pipeline_runs_qats_when_too_few_transits_fit():
    ql = _ql(*_lc(4e-4))
    ql.run_ttv_search()
    r = ql.tls_results
    assert r["qats_ran"] is True
    assert r["qats_n_transits"] == N
    assert len(r["qats_times"]) == len(r["qats_oc"]) == N
    assert np.std(r["qats_oc"]) * 1440 > 20  # the +-72 min TTV shows in the O-C


def test_pipeline_skips_qats_when_transits_fit():
    ql = _ql(*_lc(3e-3, noise=5e-4))
    ql.run_ttv_search()
    assert ql.tls_results["qats_ran"] is False


def test_qats_scale_and_missing_sector():
    t, f = _lc(8e-4)
    observed = (t < 12) | (t > 25)
    unit = qats(t[observed], f[observed], DUR, P - DELTA, P + DELTA)
    counts = qats(t[observed], 1000 * f[observed], DUR, P - DELTA, P + DELTA)
    assert counts.snr == pytest.approx(unit.snr)
    assert np.all((unit.times < 12 + DUR) | (unit.times > 25 - DUR))
    assert np.array_equal(counts.times, unit.times)
