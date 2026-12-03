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


def test_joint_gp_rejects_precession_search():
    with pytest.raises(InvalidInputError, match="gp-joint"):
        TessQuickLook("TOI-6109", flatten_method="gp-joint", precession_search=True)


def _two_sector_lc():
    """An active star in two 'sectors' 30 d apart, with an offset and a drift in the second."""
    rng = np.random.default_rng(7)
    t = np.r_[np.arange(0, 6, 2 / 1440), np.arange(36, 42, 2 / 1440)] + 2000
    phase = (t - 2001 + 1.25) % 2.5 - 1.25
    second = t > 2020
    flux = (
        1
        + 0.005 * np.sin(2 * np.pi * t / 3.4)
        + second * (0.02 + 0.003 * (t - 2036))
        - 0.002 * np.clip((0.06 - abs(phase)) / 0.015, 0, 1)
        + rng.normal(0, 1e-4, len(t))
    )
    return lk.LightCurve(
        time=Time(t, format="btjd", scale="tdb"), flux=flux, flux_err=np.full(len(t), 1e-4)
    )


def _joint_ql(lc, gp_segment_gap):
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.raw_lc = lc
    ql.flatten_method = "gp-joint"
    ql.gp_segment_gap = gp_segment_gap
    ql.tls_use_threads = 1
    ql.use_star_priors = False
    ql.Porb_min, ql.Porb_max = 1, 4
    return ql


def test_segmented_joint_gp_finds_the_transit_and_keeps_a_raw_unit_trend():
    lc = _two_sector_lc()
    ql = _joint_ql(lc, gp_segment_gap=2.0)
    ql.run_tls()
    assert abs(ql.tls_results.period - 2.5) < 0.01
    # The trend overlays the raw flux: trend * flat reproduces the raw light curve.
    raw = np.interp(ql.flat_lc.time.value, ql.raw_lc.time.value, ql.raw_lc.flux.value)
    trend = np.interp(ql.flat_lc.time.value, ql.trend_lc.time.value, ql.trend_lc.flux.value)
    np.testing.assert_allclose(trend * ql.flat_lc.flux.value, raw, rtol=2e-3)
    # Each sector's flattened flux is centered on 1 despite the 2% offset.
    for half in (ql.flat_lc.time.value < 2020, ql.flat_lc.time.value > 2020):
        assert abs(np.median(ql.flat_lc.flux.value[half]) - 1) < 5e-4


def test_segment_gap_is_forwarded_to_the_tls_search(monkeypatch):
    from transitleastsquares import gp

    seen = {}
    real = gp.search

    def spy(*args, **kwargs):
        seen["segment_gap"] = kwargs.get("segment_gap")
        return real(*args, **kwargs)

    monkeypatch.setattr(gp, "search", spy)
    _joint_ql(_two_sector_lc(), gp_segment_gap=3.0).run_tls()
    assert seen["segment_gap"] == 3.0


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"flatten_method": "biweight", "gp_segment_gap": 1.0}, "gp-joint"),
        ({"flatten_method": "gp-joint", "gp_segment_gap": 0.0}, "positive"),
        ({"flatten_method": "gp-joint", "gp_segment_gap": float("nan")}, "positive"),
    ],
)
def test_gp_segment_gap_is_validated(kwargs, message):
    with pytest.raises(InvalidInputError, match=message):
        TessQuickLook("TOI-6109", **kwargs)


def test_edge_mask_trims_each_segment_split_at_wotan_breaks():
    from quicklook.joint_gp import edge_mask

    step = 2 / 1440
    t = np.r_[np.arange(0, 5, step), np.arange(5.5, 10, step), np.arange(20, 25, step)]
    keep = edge_mask(t, 0.25)
    # Ends of the data and both sides of the 10 d gap (> 1 d break) are trimmed ...
    assert not keep[(t < 0.25) | (t > 24.75)].any()
    assert not keep[(t > 9.75) & (t < 20.25)].any()
    # ... a 0.5 d gap is not a break, and nothing is trimmed with a zero cutoff.
    assert keep[(t > 4.5) & (t < 6)].all()
    assert edge_mask(t, 0.0).all()


def test_joint_gp_edge_cutoff_removes_a_segment_start_ramp():
    lc = _two_sector_lc()
    t, f = lc.time.value, lc.flux.value.copy()
    start = t < t[0] + 0.08  # a 13 ppt ramp over the first ~2 h, as in TOI-6109 sector 18
    f[start] -= 0.013 * (1 - (t[start] - t[0]) / 0.08)
    ramped = lk.LightCurve(time=lc.time, flux=f, flux_err=lc.flux_err)
    ql = _joint_ql(ramped, gp_segment_gap=None)
    ql.joint_edge_cutoff = 0.1
    ql.run_tls()
    assert ql.flat_lc.time.value.min() >= t[0] + 0.1
    assert abs(ql.tls_results.period - 2.5) < 0.01


@pytest.mark.parametrize(
    ("edge_cutoff", "wotan", "joint"), [(None, 0.1, 0.0), (0.25, 0.25, 0.25), (0.0, 0.0, 0.0)]
)
def test_edge_cutoff_defaults_differ_for_wotan_and_gp_joint(edge_cutoff, wotan, joint):
    from quicklook.tql import _resolve_edge_cutoff

    assert _resolve_edge_cutoff(edge_cutoff) == (wotan, joint)


@pytest.mark.parametrize("bad", [-0.1, float("nan"), float("inf")])
def test_edge_cutoff_is_validated(bad):
    from quicklook.tql import _resolve_edge_cutoff

    with pytest.raises(InvalidInputError, match="edge_cutoff"):
        _resolve_edge_cutoff(bad)
