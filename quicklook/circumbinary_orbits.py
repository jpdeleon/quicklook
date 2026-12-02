"""Event-based ranking of circular, prograde coplanar circumbinary trial orbits."""

from itertools import combinations, product

import numpy as np
from scipy.optimize import brentq


def binary_coordinates(time, fit):
    """B relative to A in units of binary semimajor axis, before sky inclination."""
    e = fit["eccentricity"]
    w = np.radians(fit["omega_deg"])
    f0 = np.pi / 2 - w
    E0 = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f0 / 2), np.sqrt(1 + e) * np.cos(f0 / 2))
    n = 2 * np.pi / fit["period_days"]
    M = (E0 - e * np.sin(E0) + n * (time - fit["epoch_bjd"]) + np.pi) % (2 * np.pi) - np.pi
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(16):
        step = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        E -= step
        if np.max(abs(step)) < 1e-12:
            break
    X, Y = np.cos(E) - e, np.sqrt(1 - e**2) * np.sin(E)
    dE = n / (1 - e * np.cos(E))
    vx = (-np.sin(E) * np.cos(w) - np.sqrt(1 - e**2) * np.cos(E) * np.sin(w)) * dE
    return X * np.cos(w) - Y * np.sin(w), X * np.sin(w) + Y * np.cos(w), vx


def conjunction_offset(x, period, binary_period):
    # Near inferior conjunction x_p = -a_p sin(2 pi (t - T) / P).
    return np.arcsin(x / (period / binary_period) ** (2 / 3)) * period / (2 * np.pi)


def period_seeds(t1, t2, x1, x2, pb, lo, hi):
    def separation(p):
        return t2 - t1 + conjunction_offset(x2, p, pb) - conjunction_offset(x1, p, pb)

    # At these period bounds each stellar displacement is below P/4.
    for cycle in range(int(abs(t2 - t1) / lo + 0.5) + 1):

        def equation(p, cycle=cycle):
            return separation(p) - cycle * p

        left, right = equation(lo), equation(hi)
        if left * right <= 0:
            yield brentq(equation, lo, hi)
        elif cycle == 0 and abs(t2 - t1) < pb:
            # Same-conjunction pairs allow a broad range once durations are included.
            yield from np.geomspace(lo, hi, 12)


def covered_misses(frame, fit, orbit, star_xy, radii, events):
    """Count predicted, well sampled same-host crossings detectable at local noise level."""
    t = frame.time.to_numpy()
    flux = frame.masked_flat_flux.to_numpy()
    error = frame.normalized_error.to_numpy()
    source = frame.source.to_numpy()
    p, epoch, q = orbit["trial_period_days"], orbit["conjunction_bjd"], orbit["mass_ratio"]
    a = (p / fit["period_days"]) ** (2 / 3)
    angle = 2 * np.pi * (t - epoch) / p
    px, py = -a * np.sin(angle), a * np.cos(angle)
    cosi = np.cos(np.radians(fit["inclination_deg"]))
    misses = []
    for h, factor in enumerate((-q / (1 + q), 1 / (1 + q))):
        host = "AB"[h]
        assigned = [events[m["event"] - 1] for m in orbit["matches"] if m["star"] == host]
        if not assigned:
            continue
        depth = min(e["depth"] for e in assigned)
        x, y, vx = (s * factor for s in star_xy)
        impact = abs((py - y) * cosi) / radii[h]
        transit = (py > y) & ((px - x) ** 2 + ((py - y) * cosi) ** 2 < radii[h] ** 2)
        indices = np.flatnonzero(transit)
        breaks = (np.diff(indices) > 1) | (np.diff(source[indices]) != 0)
        breaks |= np.diff(t[indices]) > fit["period_days"] / 2
        for part in np.split(indices, np.flatnonzero(breaks) + 1):
            if len(part) < 3:
                continue
            i = part[np.argmin(abs(px[part] - x[part]))]
            velocity = abs(-a * 2 * np.pi / p * np.cos(angle[i]) - vx[i])
            if impact[i] > 0.8 or velocity < 1e-9:
                continue
            duration = 2 * radii[h] * np.sqrt(1 - impact[i] ** 2) / velocity
            center = t[i]
            if any(abs(e["t0"] - center) <= (duration + e["duration"]) / 2 for e in events):
                continue
            left, right = np.searchsorted(t, [center - 1.5 * duration, center + 1.5 * duration])
            dt = t[left:right] - center
            yloc = flux[left:right]
            ok = np.isfinite(yloc) & (source[left:right] == source[i])
            if len(dt) < 5 or np.any(source[left:right] != source[i]):
                continue
            cadence = np.median(np.diff(t[left:right]))
            core = abs(dt) <= duration / 2
            bins = [dt < -duration / 2, core, dt > duration / 2]
            if any(sum(ok & b) < max(3, 0.8 * duration / cadence) for b in bins):
                continue
            baseline = yloc[ok & ~core]
            # Conservative per-cadence noise threshold, including local variability.
            noise = max(
                np.median(error[left:right][ok]),
                1.4826 * np.median(abs(baseline - np.median(baseline))),
            )
            if depth >= 7 * noise and np.median(baseline) - np.median(yloc[ok & core]) < depth / 2:
                misses.append(dict(bjd=float(center), star=host))
    return misses


def link_events(frame, fit, events, prior):
    """Rank discrete aliases. Event IDs are one-based positions in the saved list."""
    pb = fit["period_days"]
    lo, hi = 3 * pb, max(30 * pb, 2 * np.ptp(frame.time))
    ratios = [prior["mass_ratio"]] if "mass_ratio" in prior else [0.25, 0.5, 1.0, 2.0]
    if any(not np.isfinite(q) or q <= 0 for q in ratios):
        raise ValueError("mass_ratio must be positive (M_B/M_A)")
    output = dict(period_bounds_days=[lo, hi], mass_ratios=ratios, hypotheses=[])
    if len(events) < 2:
        return output
    t = np.array([e["t0"] for e in events])
    duration = np.array([e["duration"] for e in events])
    cadence = np.array([e["exposure_days"] for e in events])
    eclipse = np.array([e["eclipse_overlap"] for e in events])
    rx, ry, rv = binary_coordinates(t, fit)
    k = fit["radius_ratio"]
    radii = fit["radius_sum_over_a"] * np.array([1.0, k]) / (1 + k)
    cosi = np.cos(np.radians(fit["inclination_deg"]))
    best = {}
    # Overlapping eclipses can join a hypothesis, but at least one seed must
    # be independently observable outside the binary eclipse.
    for q in ratios:
        factors = np.array([-q, 1.0]) / (1 + q)
        x, y, v = (arr[:, None] * factors for arr in (rx, ry, rv))
        for i, j in combinations(np.argsort(t), 2):
            if eclipse[i] and eclipse[j]:
                continue
            for h, g in product(range(2), repeat=2):
                for p in period_seeds(t[i], t[j], x[i, h], x[j, g], pb, lo, hi):
                    epoch = t[i] + conjunction_offset(x[i, h], p, pb)
                    angle = 2 * np.pi * (t - epoch) / p
                    a = (p / pb) ** (2 / 3)
                    px, py = -a * np.sin(angle), a * np.cos(angle)
                    velocity = (-a * 2 * np.pi / p * np.cos(angle))[:, None] - v
                    speed = abs(velocity)
                    impact = (py[:, None] - y) * cosi / radii
                    chord = 2 * radii * np.sqrt(np.maximum(0, 1 - impact**2))
                    predicted = chord / np.maximum(speed, 1e-10)
                    offset = abs(px[:, None] - x) / np.maximum(speed, 1e-10)
                    time_cost = offset / (duration[:, None] / 2 + cadence[:, None])
                    width_cost = abs(np.log(np.maximum(predicted, 1e-12) / duration[:, None]))
                    valid = (py[:, None] > y) & (time_cost <= 1) & (width_cost <= np.log(3))
                    costs = np.where(valid, time_cost**2 + width_cost**2, np.inf)
                    # The generating pair fixes its host assignments.
                    costs[i, 1 - h] = costs[j, 1 - g] = np.inf
                    hosts = np.argmin(costs, axis=1)
                    cost = costs[np.arange(len(t)), hosts]
                    ids = np.flatnonzero(np.isfinite(cost))
                    if not (np.isfinite(cost[i]) and np.isfinite(cost[j])):
                        continue
                    # Prevent two nearby dips from claiming the same crossing of a star.
                    crossing = t[ids] - (px[ids] - x[ids, hosts[ids]]) / velocity[ids, hosts[ids]]
                    accepted = []
                    for z in np.argsort(cost[ids]):
                        if all(
                            hosts[ids[z]] != hosts[ids[b]]
                            or abs(crossing[z] - crossing[b])
                            > min(duration[ids[z]], duration[ids[b]]) / 2
                            for b in accepted
                        ):
                            accepted.append(z)
                    ids = ids[sorted(accepted)]
                    if i not in ids or j not in ids:
                        continue
                    cycles = np.rint((t[ids] - epoch) / p).astype(int)
                    first_cycle = int(cycles.min())
                    cycles -= first_cycle
                    score = np.sum(np.where(eclipse[ids], 0.25, 3.0) - 0.5 * cost[ids])
                    key = (
                        q,
                        tuple(zip(ids, hosts[ids], cycles)),
                        round(p, 7),
                        round(epoch + first_cycle * p, 7),
                    )
                    if key in best and best[key]["score"] >= score:
                        continue
                    matches = [
                        dict(
                            event=int(idx) + 1,
                            star="AB"[hosts[idx]],
                            conjunction=int(c),
                            predicted_duration_days=predicted[idx, hosts[idx]],
                            timing_discrepancy_days=offset[idx, hosts[idx]],
                        )
                        for idx, c in zip(ids, cycles)
                    ]
                    n = len(set(cycles))
                    best[key] = dict(
                        score=float(score),
                        mass_ratio=q,
                        trial_period_days=p,
                        period_days=p if n > 1 else None,
                        conjunction_bjd=epoch + first_cycle * p,
                        distinct_conjunctions=n,
                        matches=matches,
                    )
    ranked = sorted(best.values(), key=lambda r: -r["score"])
    star_xy = binary_coordinates(frame.time.to_numpy(), fit)
    final = []

    def signature(orbit):
        return (
            orbit["mass_ratio"],
            tuple((m["event"], m["star"], m["conjunction"]) for m in orbit["matches"]),
        )

    for orbit in ranked:
        # Missing-event penalties are nonnegative. Once this bound falls
        # below the current top twenty, later trials cannot enter the list.
        if len(final) == 20 and orbit["score"] <= final[-1]["score"]:
            break
        misses = covered_misses(frame, fit, orbit, star_xy, radii, events)
        orbit["detectable_missing_crossings"] = misses
        orbit["score"] -= 2 * len(misses)
        previous = next((r for r in final if signature(r) == signature(orbit)), None)
        if previous is not None:
            if previous["score"] >= orbit["score"]:
                continue
            final.remove(previous)
        final.append(orbit)
        final.sort(key=lambda r: -r["score"])
        del final[20:]
    output["hypotheses"] = final
    return output
