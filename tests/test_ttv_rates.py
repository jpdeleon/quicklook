"""Batch TTV rate against the Kepler catalogue (#42, step 6)."""

import numpy as np
import pytest

from quicklook.ttv_rates import (
    KEPLER_RATE_ALL,
    TTVRecord,
    compare_with_kepler,
    format_comparison,
    load_records,
    record_from_results,
)


def _records(n, k, n_short=0, periods=None, amplitudes=None):
    recs = [TTVRecord(f"t{i}", 5, i < k, i < k, 3.0, 1e-3) for i in range(n)]
    recs += [TTVRecord(f"s{i}", 2, False, False, 3.0, np.nan) for i in range(n_short)]
    if periods is not None:
        recs = [
            TTVRecord(r.name, r.n_timed, r.detected, r.detected_raw, p, a)
            for r, p, a in zip(recs, periods, amplitudes)
        ]
    return recs


def test_kepler_rate_from_mazeh_2013():
    assert KEPLER_RATE_ALL == pytest.approx(143 / 1960)


def test_rate_at_kepler_level_is_not_an_excess():
    c = compare_with_kepler(_records(100, 7, n_short=40))
    assert c.n_timed == 100  # targets with < 3 timed transits are excluded
    assert c.rate == pytest.approx(0.07)
    assert not c.excess
    assert c.rate_ci[0] < KEPLER_RATE_ALL < c.rate_ci[1]


def test_marginal_excess_is_reported_and_ci_is_two_sided():
    c = compare_with_kepler(_records(39, 7))
    assert not c.excess
    assert "marginally above" in format_comparison(c)
    assert c.rate_ci[1] < 0.5


def test_rate_far_above_kepler_is_flagged():
    c = compare_with_kepler(_records(40, 12))
    assert c.excess
    assert "EXCESS" in format_comparison(c)


def test_period_amplitude_trend_needs_enough_detections():
    assert np.isnan(compare_with_kepler(_records(50, 3)).trend_rho)
    periods = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0] + [3.0] * 44
    amps = [1e-3, 2e-3, 4e-3, 8e-3, 1.6e-2, 3.2e-2] + [1e-3] * 44
    c = compare_with_kepler(_records(50, 6, periods=periods, amplitudes=amps))
    assert c.trend_rho == pytest.approx(1.0)
    falling = compare_with_kepler(
        _records(50, 6, periods=periods, amplitudes=amps[5::-1] + amps[6:])
    )
    assert "amplitude falls with period" in format_comparison(falling)


def test_no_timed_targets_raises():
    with pytest.raises(ValueError):
        compare_with_kepler(_records(0, 0, n_short=5))


def test_record_from_results_and_h5_loading(tmp_path):
    from quicklook import h5io

    assert record_from_results("x", {"ttv_search": False}) is None
    res = {
        "ttv_search": True,
        "n_ttv_transits": 6,
        "ttv_detected": False,
        "ttv_detected_raw": True,
        "ttv_period": 4.2,
        "ttv_amplitude": 2e-3,
    }
    h5io.save(tmp_path / "a_s01_tls.h5", res)
    h5io.save(tmp_path / "a_s01_tls_p2.h5", res)  # iterative candidate: skipped
    (rec,) = load_records(tmp_path)
    assert rec.n_timed == 6 and rec.detected_raw and not rec.detected


def test_cli_ttv_rate(tmp_path):
    from typer.testing import CliRunner

    from quicklook import h5io
    from quicklook.cli.app import app

    for i in range(10):
        h5io.save(
            tmp_path / f"t{i}_tls.h5",
            {"ttv_search": True, "n_ttv_transits": 5, "ttv_detected": i == 0},
        )
    out = CliRunner().invoke(app, ["ttv-rate", str(tmp_path)])
    assert out.exit_code == 0, out.output
    assert "Timed targets (>= 3 transits): 10" in out.output
    assert CliRunner().invoke(app, ["ttv-rate", str(tmp_path / "nope")]).exit_code != 0
