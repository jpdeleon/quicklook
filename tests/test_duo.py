"""Duotransit pairing and period aliases. Offline, synthetic light curves."""

import numpy as np
import pytest

from quicklook.duo import (
    DuoPair,
    duo_aliases,
    duration_likelihood,
    events_consistent,
    find_duo,
)
from quicklook.single_event import SingleEvent, classify_events, single_event_search

CADENCE = 120 / 86400
SECTORS = ((0.0, 27.0), (700.0, 727.0))  # e.g. TESS year 1 and year 3


def _time(sectors=SECTORS):
    return np.concatenate([np.arange(lo, hi, CADENCE) for lo, hi in sectors])


def _event(t0, depth=0.004, duration=0.3, snr=30.0):
    return SingleEvent(
        t0=t0,
        duration=duration,
        depth=depth,
        snr=snr,
        delta_bic_null=200.0,
        delta_bic_systematics=150.0,
        dist_to_gap=5.0,
        n_in=200,
    )


# --- consistency -----------------------------------------------------------------


def test_matching_events_are_consistent():
    assert events_consistent(_event(10.0), _event(710.0, depth=0.0042, duration=0.32))


def test_depth_mismatch_is_inconsistent():
    assert not events_consistent(_event(10.0, depth=0.004), _event(710.0, depth=0.008))


def test_duration_mismatch_is_inconsistent():
    assert not events_consistent(_event(10.0, duration=0.2), _event(710.0, duration=0.45))


def test_small_depth_difference_at_high_snr_is_tolerated():
    # Box fits bias depths by a few percent, which exceeds depth/SNR at SNR ~ 100.
    a, b = _event(10.0, depth=0.00396, snr=95.0), _event(710.0, depth=0.00372, snr=92.0)
    assert events_consistent(a, b)


def test_low_snr_depth_difference_is_tolerated():
    a, b = _event(10.0, depth=0.004, snr=8.0), _event(710.0, depth=0.0055, snr=8.0)
    assert events_consistent(a, b)


# --- aliases -------------------------------------------------------------------------


def test_aliases_are_delta_t_over_n_and_respect_coverage():
    aliases = duo_aliases(_time(), _event(10.0), _event(710.0))
    periods = np.array([a.period for a in aliases])
    ns = np.array([a.n for a in aliases])
    assert np.allclose(periods, 700.0 / ns)
    assert 700.0 in periods  # n=1
    # Shorter than ~17 d puts another transit inside sector 1 (10 + P < 27).
    assert periods.min() >= 17.0 - 0.5
    assert len(aliases) == len(set(ns))


def test_alias_with_extra_transit_in_data_is_excluded():
    # A third sector covering 360 d excludes n=2 (P=350 -> transit at 360).
    time = _time(SECTORS + ((350.0, 377.0),))
    ns = {a.n for a in duo_aliases(time, _event(10.0), _event(710.0))}
    assert 2 not in ns
    assert 1 in ns


def test_alias_weights_are_normalised_and_disfavour_too_long_durations():
    aliases = duo_aliases(_time(), _event(10.0, duration=0.3), _event(710.0, duration=0.3))
    weights = {a.n: a.weight for a in aliases}
    assert sum(weights.values()) == pytest.approx(1.0)
    # P=700/41~17 d: a 7 h transit is far longer than a central transit there.
    shortest = max(weights)
    assert weights[shortest] < max(weights.values()) / 100


def test_duration_likelihood_peaks_below_central_duration_and_has_a_tail():
    assert duration_likelihood(0.2, 0.3) > duration_likelihood(0.05, 0.3)
    assert duration_likelihood(0.6, 0.3) < duration_likelihood(0.29, 0.3) / 100
    assert duration_likelihood(0.6, 0.3) > 0


# --- pairing ---------------------------------------------------------------------------


def test_find_duo_pairs_consistent_events():
    pair = find_duo(_time(), (_event(10.0), _event(710.0)))
    assert isinstance(pair, DuoPair)
    assert pair.delta_t == pytest.approx(700.0)
    assert pair.first.t0 < pair.second.t0
    assert pair.aliases


def test_find_duo_rejects_inconsistent_events():
    assert find_duo(_time(), (_event(10.0, depth=0.002), _event(710.0, depth=0.01))) is None


def test_find_duo_needs_two_events():
    assert find_duo(_time(), (_event(10.0),)) is None


def test_find_duo_skips_pairs_with_no_allowed_alias():
    # 5 d apart inside one sector: every P = 5/n puts a third transit in the data.
    time = _time(((0.0, 27.0),))
    assert find_duo(time, (_event(10.0), _event(15.0))) is None


def test_classify_duo():
    assert classify_events(n_events=2, tls_periodic=False, n_unexplained=2, has_duo=True) == "duo"
    assert classify_events(n_events=2, tls_periodic=True, n_unexplained=2, has_duo=True) == (
        "periodic"
    )


# --- end to end on a two-sector light curve ----------------------------------------------


def test_detector_and_pairing_on_two_sector_light_curve():
    rng = np.random.default_rng(2)
    t = _time()
    f = 1 + rng.normal(0, 5e-4, t.size)
    for t0 in (10.0, 710.0):
        f[np.abs(t - t0) < 0.15] -= 0.004
    events = single_event_search(t, f).events
    assert len(events) == 2
    pair = find_duo(t, events)
    assert pair is not None
    assert pair.delta_t == pytest.approx(700.0, abs=0.1)


# --- template scoring of partial coverage (Kovacs 2019) ------------------------------

# Sector 1 ends half-way through the transit that P = 25 d (n = 28) predicts at
# t = 35, so that alias survives the coverage cut but the partial data test it.
PARTIAL = ((0.0, 35.0), (700.0, 727.0))
N_PARTIAL = 28


def _flux(time, t0s, depth=0.004, duration=0.3, noise=1e-3, seed=0):
    f = 1 + np.random.default_rng(seed).normal(0, noise, time.size)
    for t0 in t0s:
        f[np.abs(time - t0) < duration / 2] -= depth
    return f


def _weight(aliases, n):
    return next(a.weight for a in aliases if a.n == n)


def test_template_dchi2_is_zero_without_data_at_predicted_epochs():
    from quicklook.duo import template_dchi2

    t = _time()
    f = _flux(t, (10.0, 710.0))
    assert template_dchi2(t, f, 1e-3, 10.0, 700.0, 0.004, 0.3, observed=(0, 1)) == 0.0


def test_half_seen_dip_favours_its_alias():
    t = _time(PARTIAL)
    a, b = _event(10.0), _event(710.0)
    prior = duo_aliases(t, a, b)
    assert any(x.n == N_PARTIAL for x in prior)
    seen = duo_aliases(t, a, b, flux=_flux(t, (10.0, 35.0, 710.0)))
    flat = duo_aliases(t, a, b, flux=_flux(t, (10.0, 710.0)))
    alias_seen = next(x for x in seen if x.n == N_PARTIAL)
    alias_flat = next(x for x in flat if x.n == N_PARTIAL)
    assert alias_seen.template_dchi2 < -10 < 10 < alias_flat.template_dchi2
    assert _weight(seen, N_PARTIAL) > _weight(prior, N_PARTIAL) > _weight(flat, N_PARTIAL)
    assert max(seen, key=lambda x: x.weight).n == N_PARTIAL
    assert sum(x.weight for x in seen) == pytest.approx(1.0)


def test_aliases_without_partial_coverage_keep_their_relative_weights():
    t = _time(PARTIAL)
    a, b = _event(10.0), _event(710.0)
    prior = {x.n: x.weight for x in duo_aliases(t, a, b)}
    scored = {x.n: x for x in duo_aliases(t, a, b, flux=_flux(t, (10.0, 710.0)))}
    untouched = [n for n, x in scored.items() if x.template_dchi2 == 0.0]
    assert len(untouched) >= 2
    n1, n2 = untouched[:2]
    assert scored[n1].weight / scored[n2].weight == pytest.approx(prior[n1] / prior[n2])
