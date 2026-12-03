"""Sector quality: unconstrained or missed sectors must not drive the b trend."""

from dataclasses import replace

import numpy as np
import pytest
from test_precession import (
    A_RS,
    DAYS_PER_YEAR,
    PERIOD,
    RP,
    SECTOR_DAYS,
    SECTOR_STARTS,
    T0,
    _duration,
    _sector_lc,
    _stitched,
    _trend_fits,
)

from quicklook import precession
from quicklook.precession_quality import corrupted_windows
from quicklook.precession import (
    SectorSpan,
    assess_precession,
    extract_sector_transits,
    search_precession,
)

pytest.importorskip("pizzetti")


def _spans(starts=SECTOR_STARTS):
    return [SectorSpan(k + 1, s - 0.1, s + SECTOR_DAYS) for k, s in enumerate(starts)]


def _data(b_values, noise_seed=0):
    parts = [
        _sector_lc(s, b, noise_seed + k) for k, (s, b) in enumerate(zip(SECTOR_STARTS, b_values))
    ]
    time = np.concatenate([p[0] for p in parts])
    flux = np.concatenate([p[1] for p in parts])
    return time, flux, np.full(time.size, 4e-4)


def _search(time, flux, err, **kwargs):
    return search_precession(
        time, flux, err, _spans(), PERIOD, T0, _duration(), a_rs_prior=(A_RS, 0.1), **kwargs
    )


@pytest.mark.parametrize("bad_error", [0.0, 7e-15, np.inf, np.nan])
def test_one_degenerate_error_neither_cancels_nor_dominates_the_trend(bad_error):
    fits = _trend_fits(0.05, years=(0, 1, 2, 3, 4))
    fits[2] = replace(fits[2], b=1.35, b_err=bad_error)

    result = assess_precession(fits, a_rs=A_RS)

    assert result.db_dt == pytest.approx(0.05)
    assert result.db_dt_err > 1e-6
    assert "excluded_sectors" in result.flags
    assert len(result.sector_fits) == 5


def test_marked_sectors_are_left_out_and_named_when_too_few_remain():
    fits = _trend_fits(0.05, years=(0, 1, 2))
    fits = [replace(fits[0], quality="no_transit"), replace(fits[1], quality="no_transit"), fits[2]]

    result = assess_precession(fits, a_rs=A_RS, a_rs_err=0.2)

    assert result.models is None
    assert (result.a_rs, result.a_rs_err) == (A_RS, 0.2)
    assert "S0 no_transit" in result.reason and "S1 no_transit" in result.reason
    assert not result.is_candidate


def test_excluding_most_sectors_blocks_a_candidate():
    fits = _trend_fits(0.05, years=(0, 1, 2, 3, 4, 5, 6))
    fits = [
        replace(f, quality="no_transit") if k in (1, 2, 4, 5) else f for k, f in enumerate(fits)
    ]

    result = assess_precession(fits, a_rs=A_RS)

    assert "most_sectors_excluded" in result.flags
    assert not result.is_candidate


def test_vanished_transit_is_marked_and_cannot_make_a_candidate():
    time, flux, err = _data([0.8, 0.8, 0.8, 0.8])
    gone = (time >= SECTOR_STARTS[2]) & (time < SECTOR_STARTS[2] + SECTOR_DAYS)
    flux = np.where(gone, 1 + np.random.default_rng(1).normal(0, 4e-4, time.size), flux)

    result = _search(time, flux, err)

    quality = {f.sector: f.quality for f in result.sector_fits}
    assert quality == {1: "", 2: "", 3: "no_transit", 4: ""}
    assert not result.is_candidate
    assert result.db_dt_err > 1e-4


def test_b_pinned_at_zero_gets_a_finite_error_from_the_likelihood():
    result = _search(*_data([0.0, 0.0, 0.0, 0.0]))

    assert all(1e-3 < f.b_err < 1.0 for f in result.sector_fits)
    assert all(f.quality == "" for f in result.sector_fits)
    assert result.models is not None
    assert "b_at_boundary" in result.flags and not result.is_candidate


def test_block_jacobian_matches_dense_finite_differences():
    time, flux, err = _data([0.8, 0.8, 0.8, 0.8])
    sectors = precession.extract_sector_transits(time, flux, err, _spans(), PERIOD, T0, _duration())
    models = precession._make_models(
        sectors, PERIOD, T0, (0.35, 0.25), precession.import_pizzetti()
    )
    theta, _, _ = precession._initial_guess(sectors, PERIOD, T0, _duration(), 0.5)
    prior = (A_RS, 1.0)
    base = precession._residuals(theta, models, T0, prior)
    dense = np.empty((base.size, theta.size))
    for j in range(theta.size):
        step = np.sqrt(np.finfo(float).eps) * max(1.0, abs(theta[j]))
        moved = theta.copy()
        moved[j] += step
        dense[:, j] = (precession._residuals(moved, models, T0, prior) - base) / step

    fast = precession._jacobian(theta, models, T0, prior)

    np.testing.assert_allclose(fast, dense, rtol=1e-4, atol=1e-3)


def test_clean_data_keeps_every_sector():
    result = search_precession(*_stitched(0.05), PERIOD, T0, _duration())

    assert all(f.quality == "" for f in result.sector_fits)
    assert "excluded_sectors" not in result.flags
    assert RP and DAYS_PER_YEAR


@pytest.mark.parametrize("b, flagged", [(0.25, True), (0.7, False)])
def test_low_impact_parameter_is_flagged_but_does_not_block(b, flagged):
    fits = _trend_fits(0.005, years=(0, 1, 2, 3))
    fits = [replace(f, b=b + 0.005 * k) for k, f in enumerate(fits)]

    result = assess_precession(fits, a_rs=A_RS)

    assert ("low_b" in result.flags) is flagged
    assert "low_b" not in precession.BLOCKING_FLAGS


def _with_excursion(drop, side=(0.0, 0.4)):
    """Stitched data with one transit window of sector 2 offset on one side."""
    time, flux, err, spans = _stitched(0.0)
    center = T0 + (np.ceil((spans[1].tmin - T0) / PERIOD) + 1) * PERIOD
    window = (time - center > side[0] * PERIOD) & (time - center < side[1] * PERIOD)
    assert window.any()
    return time, np.where(window, flux - drop, flux), err, spans, center


def _extract(time, flux, err, spans):
    return extract_sector_transits(time, flux, err, spans, PERIOD, T0, _duration())


def test_excursion_deeper_than_the_transit_drops_only_that_window():
    time, flux, err, spans, center = _with_excursion(5 * RP**2)
    clean = _extract(*_stitched(0.0))

    sectors = _extract(time, flux, err, spans)

    assert [s.n_transits for s in sectors][1] == clean[1].n_transits - 1
    assert not np.any(np.abs(sectors[1].time - center) < _duration())
    assert [s.time.size for s in sectors][::2] == [s.time.size for s in clean][::2]


def test_transit_sized_offset_is_kept_as_it_may_be_a_timing_variation():
    time, flux, err, spans, _ = _with_excursion(RP**2)

    sectors = _extract(time, flux, err, spans)

    assert [s.time.size for s in sectors] == [s.time.size for s in _extract(*_stitched(0.0))]


def test_shifted_transits_are_kept_when_most_windows_miss_the_transit():
    duration, depth = 0.1, 0.01
    phase = np.linspace(-0.25, 0.25, 251)
    rng = np.random.default_rng(0)
    windows = [(phase, 1 + rng.normal(0, 3e-4, phase.size), 1.0, 3e-4) for _ in range(12)]
    # Large timing variations: two transits land outside the central duration.
    for k, shift in ((3, 0.15), (8, -0.15)):
        flux = windows[k][1] - depth * (np.abs(phase - shift) < duration / 2)
        windows[k] = (phase, flux, 1.0, 3e-4)

    assert not any(corrupted_windows(windows, duration))
