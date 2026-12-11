"""Periodic transit search with TLS's rotation GP on unflattened photometry."""

import astropy.units as u
import lightkurve as lk
import numpy as np
from transitleastsquares import gp
from transitleastsquares.gp.events import template_table
from transitleastsquares.stats import intransit_stats, period_uncertainty


EDGE_BREAK_TOLERANCE = 1.0  # days: the break_tolerance of the Wotan flattening in tql


def edge_mask(t, edge_cutoff, break_tolerance=EDGE_BREAK_TOLERANCE):
    """True for cadences at least edge_cutoff days inside their stretch of data.

    Stretches are separated by gaps longer than break_tolerance (sorted t, days).
    """
    t = np.asarray(t, float)
    if not edge_cutoff > 0 or len(t) == 0:
        return np.ones(len(t), bool)
    breaks = np.flatnonzero(np.diff(t) > break_tolerance)
    starts = np.r_[t[0], t[breaks + 1]]
    ends = np.r_[t[breaks], t[-1]]
    stretch = np.searchsorted(starts, t, side="right") - 1
    return (t - starts[stretch] >= edge_cutoff) & (ends[stretch] - t >= edge_cutoff)


def search(lc, flux_err, power_kwargs, segment_gap=None, edge_cutoff=0.0):
    """Joint rotation-GP transit search on raw photometry.

    segment_gap: None (one GP filter over the whole light curve), or gaps longer
    than this (days) split it into segments, e.g. TESS sectors. Each segment is
    normalised by its median and a polynomial and gets its own filter and free
    mean in the search; the GP hyperparameters are still fitted on all segments.
    edge_cutoff: days removed from both edges of every stretch of data between
    gaps longer than EDGE_BREAK_TOLERANCE (as Wotan's edge_cutoff), before the fit.
    Returns (TLS-style result values, flattened light curve, trend in raw flux).
    """
    t = lc.time.value
    y = lc.flux.value
    err = np.asarray(flux_err, dtype=float)
    valid = np.isfinite(t) & np.isfinite(y) & np.isfinite(err) & (y > 0) & (err > 0)
    t, indices = np.unique(t[valid], return_index=True)
    if len(t) < 10:
        raise ValueError(
            "gp-joint requires at least ten distinct cadences with positive flux and errors"
        )
    y, err = y[valid][indices], err[valid][indices]
    inside = edge_mask(t, edge_cutoff)
    if inside.sum() < 10:
        raise ValueError(f"edge_cutoff={edge_cutoff} d leaves fewer than ten cadences")
    t, y, err = t[inside], y[inside], err[inside]
    scale = np.median(y)
    y, err = y / scale, err / scale
    if np.median(np.diff(t)) < 9 / 1440:
        _, bins = np.unique(np.floor((t - t[0]) * 144), return_inverse=True)
        weights = err**-2
        total = np.bincount(bins, weights)
        t = np.bincount(bins, t) / np.bincount(bins)
        y = np.bincount(bins, weights * y) / total
        err = total**-0.5

    # GP search accepts stellar bounds, but has no central mass/radius kwargs.
    kwargs = {k: v for k, v in power_kwargs.items() if k not in ("R_star", "M_star")}
    if kwargs["period_max"] > np.ptp(t) / 2:
        kwargs["grid_transits_min"] = 1  # extend grid while still requiring two events
    peak = gp.search(
        t,
        y,
        err,
        baseline="rotation",
        oversampling_factor=3,
        trend=True,
        segment_gap=segment_gap,
        **kwargs,
    )

    keep = peak.use & np.isfinite(peak.trend) & (peak.trend > 0)
    # Construct times on the original mission clock, including its scale/format.
    time = lc.time[0] + (peak.time - lc.time.value[0]) * u.day
    trend = lk.LightCurve(time=time, flux=_raw_trend(peak, y) * scale, meta=lc.meta.copy())
    flat = lk.LightCurve(
        time=time[keep],
        flux=peak.flux[keep] / peak.trend[keep],
        flux_err=peak.flux_err[keep] / peak.trend[keep],
        meta=lc.meta.copy(),
    )

    odd, even, so, se, _, _, counts, depths, errors = intransit_stats(
        peak.time[keep], flat.flux.value, peak.transit_times, peak.duration
    )
    template = template_table()
    width = peak.duration / peak.period
    phase = 0.5 + np.linspace(-0.5, 0.5, len(template)) * width
    values = {
        k: peak[k]
        for k in (
            "period",
            "T0",
            "duration",
            "depth",
            "depth_err",
            "snr",
            "periods",
            "power",
            "SDE",
            "SDE_raw",
            "transit_times",
        )
    }
    # model_lightcurve_time/model are left out on purpose: the joint model lives
    # on the GP's binned grid, and plot.py falls back to the folded template.
    values.update(
        period_uncertainty=abs(period_uncertainty(peak.periods, peak.power)),
        depth_fraction=peak.depth,
        rp_rs=np.sqrt(peak.depth),
        per_transit_count=counts,
        transit_depths=depths,
        transit_depths_uncertainties=errors,
        distinct_transit_count=int((counts > 0).sum()),
        odd_even_mismatch=abs(odd - even) / np.hypot(so, se) if np.hypot(so, se) > 0 else np.nan,
        model_folded_phase=np.r_[0.0, phase, 1.0],
        model_folded_model=np.r_[1.0, 1 - peak.depth * template, 1.0],
        gp_clipped_points=int((~peak.use).sum()),
    )
    return values, flat, trend


def _raw_trend(peak, y):
    """The GP trend in the units of the searched flux ``y``.

    With segment_gap, TLS returns flux and trend after dividing each segment by
    its median and polynomial. Their ratio is unchanged by that division, so
    y * trend / flux restores the trend in raw units.
    """
    if len(peak.flux) != len(y):
        raise ValueError("GP search returned a different number of cadences than it was given")
    with np.errstate(divide="ignore", invalid="ignore"):
        return y * peak.trend / peak.flux
