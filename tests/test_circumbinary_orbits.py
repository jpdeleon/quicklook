import numpy as np
import pandas as pd
import pytest
from scipy.optimize import brentq

from quicklook.circumbinary_orbits import binary_coordinates, covered_misses, link_events


def synthetic():
    # Independent circular edge-on construction, binary B-A = -sin(n_b t).
    fit = dict(
        period_days=5.0,
        epoch_bjd=0.0,
        eccentricity=0.0,
        omega_deg=0.0,
        radius_ratio=0.8,
        radius_sum_over_a=0.10,
        inclination_deg=90.0,
    )
    p, epoch, q = 33.0, 6.73, 0.8
    a = (p / 5) ** (2 / 3)
    radii = np.array([1.0, 0.8]) * 0.1 / 1.8
    t = np.arange(0, 85, 0.015)
    f = pd.DataFrame(dict(time=t, masked_flat_flux=1.0, normalized_error=0.0001, source=0))
    events = []
    for cycle, h in [(0, 0), (0, 1), (1, 0), (2, 1)]:
        c = epoch + p * cycle
        factor = [-q, 1][h] / (1 + q)

        def sep(u, c=c, factor=factor):
            return -a * np.sin(2 * np.pi * (u - c) / p) + factor * np.sin(2 * np.pi * u / 5)

        root = brentq(sep, c - 1.5, c + 1.5)
        speed = abs((sep(root + 0.00001) - sep(root - 0.00001)) / 0.00002)
        events.append(
            dict(
                t0=root,
                duration=2 * radii[h] / speed,
                depth=0.01,
                exposure_days=0.015,
                eclipse_overlap=False,
            )
        )
    return f, fit, events


def test_coplanar_alias_matches_hosts_and_two_crossings_in_one_conjunction():
    frame, fit, events = synthetic()
    result = link_events(frame, fit, events, {"mass_ratio": 0.8})
    correct = [
        h
        for h in result["hypotheses"]
        if abs(h["trial_period_days"] - 33) < 0.001 and len(h["matches"]) == 4
    ]
    assert correct
    assert [(m["star"], m["conjunction"]) for m in correct[0]["matches"]] == [
        ("A", 0),
        ("B", 0),
        ("A", 1),
        ("B", 2),
    ]
    assert correct[0]["conjunction_bjd"] == pytest.approx(6.73)
    same = link_events(frame, fit, events[:2], {"mass_ratio": 0.8})["hypotheses"]
    assert same and all(o["period_days"] is None for o in same)
    assert not link_events(frame, fit, events[:1], {})["hypotheses"]


def test_missing_penalty_requires_observed_quiet_same_host_crossing():
    frame, fit, events = synthetic()
    orbit = dict(
        trial_period_days=33.0,
        conjunction_bjd=6.73,
        mass_ratio=0.8,
        matches=[dict(event=1, star="A")],
    )
    radii = np.array([1, 0.8]) * 0.1 / 1.8

    def misses(f):
        return covered_misses(
            f, fit, orbit, binary_coordinates(f.time.to_numpy(), fit), radii, events[:1]
        )

    assert misses(frame)
    noisy = frame.assign(normalized_error=0.1)
    assert not misses(noisy)
    assert not misses(frame[frame.time < 11])
    assert not misses(frame.assign(masked_flat_flux=np.nan))
