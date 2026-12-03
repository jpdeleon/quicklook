"""Offline checks of the joint-GP search and its Quicklook result contract."""

import numpy as np
import pytest
import lightkurve as lk
from astropy.time import Time

from quicklook import h5io
from quicklook.exceptions import InvalidInputError
from quicklook.plot import _get_frac_depth
from quicklook.tql import TessQuickLook


def test_joint_gp_on_active_star(tmp_path):
    t = 2000 + np.arange(0, 12, 2 / 1440)
    phase = (t - 2001 + 1.25) % 2.5 - 1.25
    rng = np.random.default_rng(402)
    flux = (
        1
        + 0.005 * np.sin(2 * np.pi * t / 3.4)
        - 0.002 * np.clip((0.06 - abs(phase)) / 0.015, 0, 1)
        + rng.normal(0, 1e-4, len(t))
    )
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.raw_lc = lk.LightCurve(
        time=Time(t, format="btjd", scale="tdb"), flux=flux, flux_err=np.full(len(t), 1e-4)
    )
    ql.flatten_method = "gp-joint"
    ql.tls_use_threads = 1
    ql.use_star_priors = False
    ql.Porb_min, ql.Porb_max = 1, 4
    ql.run_tls()
    result = ql.tls_results
    assert abs(result.period - 2.5) < 0.01
    assert abs((result.T0 - 2001 + 1.25) % 2.5 - 1.25) < 0.02
    assert 0.08 < result.duration < 0.15
    assert 1.5 < 1e3 * _get_frac_depth(result) < 2.5
    assert len(ql.flat_lc) <= len(ql.trend_lc) < len(ql.raw_lc)
    assert ql.flat_lc.time.format == "btjd"
    h5io.save(tmp_path / "gp.h5", result)
    loaded = h5io.load(tmp_path / "gp.h5")
    np.testing.assert_array_equal(loaded["power"], result.power)
    assert loaded["depth"] == result.depth


def test_iterative_joint_gp_masks_raw_input(mock_light_curve, monkeypatch):
    from quicklook.tql import _TLSResult

    ql = TessQuickLook.__new__(TessQuickLook)
    ql.raw_lc = mock_light_curve
    ql.flat_lc = mock_light_curve[::2]
    ql.flatten_method = "gp-joint"
    ql.verbose = False
    ql.ttv_times = []
    ql.tls_results = _TLSResult(SDE=12, period=3, T0=1, duration=0.1, depth_variance_ratio=0.1)
    expected = ql.raw_lc[~ql.primary_transit_mask(ql.raw_lc)]

    def joint(remaining):
        np.testing.assert_array_equal(remaining.time.value, expected.time.value)
        return _TLSResult(SDE=1), remaining, None

    monkeypatch.setattr(ql, "_joint_gp_search", joint)
    assert ql.run_iterative_tls(min_sde=5, max_planets=2) == [ql.tls_results]


@pytest.mark.parametrize("search", ["ttv_search", "precession_search"])
def test_joint_gp_rejects_timing_and_precession_searches(search):
    with pytest.raises(InvalidInputError, match="gp-joint"):
        TessQuickLook("TOI-6109", flatten_method="gp-joint", **{search: True})
