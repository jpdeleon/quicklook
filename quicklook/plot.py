#!/usr/bin/env python
import importlib.resources as pkg_resources
import warnings
from typing import List, Tuple
import matplotlib.pyplot as pl
import numpy as np
from matplotlib.patches import Circle
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy.visualization import ZScaleInterval
from astropy.utils.data import download_file
import astropy.units as u
from astropy.table import Column

# from astroplan.plots import plot_finder_image
from quicklook.gaia_field import query_field
from scipy.ndimage import zoom
import pandas as pd
from quicklook.utils import (
    compute_secthresh,
    is_point_inside_mask,
    PadWithZeros,
    parse_aperture_mask,
    TESS_pix_scale,
)
from quicklook.measure import find_contours
from quicklook.tls_depth import legacy_depth_fraction
from loguru import logger

__all__ = [
    "use_style",
    "plot_odd_even_transit",
    "plot_secondary_eclipse",
    "plot_periodogram",
    "plot_gaia_sources_on_tpf",
    "plot_gaia_sources_on_survey",
    "query_simbad_region",
    "plot_archival_images",
    "plot_tls",
]

# http://gsss.stsci.edu/SkySurveys/Surveys.htm
dss_description = {
    "dss1": "POSS1 Red in the north; POSS2/UKSTU Blue in the south",
    "poss2ukstu_red": "POSS2/UKSTU Red",
    "poss2ukstu_ir": "POSS2/UKSTU Infrared",
    "poss2ukstu_blue": "POSS2/UKSTU Blue",
    "poss1_blue": "POSS1 Blue",
    "poss1_red": "POSS1 Red",
    "all": "best among all plates",
    "quickv": "Quick-V Survey",
    "phase2_gsc2": "HST Phase 2 Target Positioning (GSC 2)",
    "phase2_gsc1": "HST Phase 2 Target Positioning (GSC 1)",
}


def use_style(name="science"):
    with pkg_resources.path(__package__, f"{name}.mplstyle") as style_path:
        pl.style.use(str(style_path))


def _strip_for_bin(lc):
    """Drop non-numeric extra columns before calling LightCurve.bin().

    LightCurve.bin() delegates to astropy.timeseries.aggregate_downsample(),
    which sums every column. HLSP products such as QLP, TGLC, CDIPS, and
    pathos carry string-typed columns (e.g. "quality" tags, sector strings)
    that crash with::

        the resolved dtypes are not compatible with add.reduce.

    Stripping non-numeric extras keeps time/flux/flux_err and any numeric
    extras (cadenceno, etc.), so binning produces real even/odd panels
    instead of silently failing.
    """
    drop = []
    for col in list(lc.colnames):
        if col in ("time", "flux", "flux_err"):
            continue
        dtype = getattr(lc[col], "dtype", None)
        if dtype is None:
            # e.g. astropy Time/Quantity-like columns without a plain dtype;
            # aggregate_downsample cannot reduce them, so drop them.
            drop.append(col)
            continue
        try:
            is_numeric = np.issubdtype(dtype, np.number)
        except TypeError:
            is_numeric = False
        if not is_numeric:
            drop.append(col)
    if drop:
        lc.remove_columns(drop)
    for col in lc.colnames:
        if col != "time":
            lc[col] = _unmasked_native(lc[col])
    return lc


def _unmasked_native(col):
    """Return ``col`` as an unmasked, native-byte-order numeric column.

    FITS columns arrive big-endian and, for QLP, masked (e.g. det_flux_err).
    When every value in a bin is masked, nanmean yields the read-only
    ``np.ma.masked`` constant and then divides into it in place, raising
    "output array is read-only". Masked entries become NaN, which nanmean
    already skips.
    """
    mask = np.ma.getmask(col)
    has_mask = mask is not np.ma.nomask and np.any(mask)
    dtype = col.dtype
    if dtype.isnative and not has_mask and not isinstance(col, np.ma.MaskedArray):
        return col
    if has_mask and not np.issubdtype(dtype, np.floating):
        dtype = np.dtype(np.float64)
    dtype = dtype.newbyteorder("=")
    unit = getattr(col, "unit", None)
    data = np.ma.getdata(getattr(col, "value", col)).astype(dtype)
    if has_mask:
        data = np.where(np.asarray(mask), np.nan, data)
    if isinstance(col, u.Quantity):
        return u.Quantity(data, unit, copy=False)
    return Column(data, unit=unit)


def _validate_phase_xlim_delta(phase_xlim):
    """Return a validated phase half-width, or None for automatic zoom."""
    if phase_xlim is None:
        return None
    phase_xlim = float(phase_xlim)
    if not 0 < phase_xlim <= 1:
        raise ValueError("phase_xlim must be > 0 and <= 1")
    return phase_xlim


def _phase_window(center, auto_delta, phase_xlim=None):
    delta = _validate_phase_xlim_delta(phase_xlim)
    if delta is None:
        delta = auto_delta
    return center - delta, center + delta


def _as_values(col):
    return col.value if hasattr(col, "value") else np.asarray(col)


def _plot_binned_phase_lc(lc, x_transform, bin_mins, ax, **kwargs):
    binned = _strip_for_bin(lc.copy()).bin(time_bin_size=bin_mins * u.minute)
    x = x_transform(_as_values(binned.time))
    y = _as_values(binned.flux)
    yerr = None
    if hasattr(binned, "flux_err") and binned.flux_err is not None:
        yerr = _as_values(binned.flux_err)
    ax.errorbar(x, y, yerr=yerr, **kwargs)


def _get_frac_depth(tls_results):
    """Extract fractional transit depth delta in [0, 0.5] from various tls_results formats."""
    if isinstance(tls_results, dict) and "depth_fraction" in tls_results:
        return float(tls_results["depth_fraction"])
    if hasattr(tls_results, "depth") or (isinstance(tls_results, dict) and "depth" in tls_results):
        raw_depth = tls_results["depth"] if isinstance(tls_results, dict) else tls_results.depth
        return legacy_depth_fraction(np.atleast_1d(_as_values(raw_depth))[0])
    return 0.0


def _has_tls_transit_fit(tls_results) -> bool:
    """False when TLS fit no transit: duration/T0 come back NaN (HD 114082)."""
    try:
        vals = [
            float(np.squeeze(_as_values(getattr(tls_results, k))))
            for k in ("duration", "period", "T0")
        ]
    except (AttributeError, TypeError, ValueError):
        return False
    return bool(np.all(np.isfinite(vals)) and vals[0] > 0 and vals[1] > 0)


def _no_tls_fit_panel(ax):
    ax.text(0.5, 0.5, "No TLS transit fit", ha="center", va="center", transform=ax.transAxes)
    ax.set_xlabel("Orbital Phase")
    return ax


def plot_odd_even_transit(
    fold_lc, tls_results, bin_mins=10, markersize=6, ax=None, phase_xlim=None, fold_fit=None
):
    """Phase-folded transit with odd/even bins and a transit model.

    With ``fold_fit`` (``quicklook.fold_fit.FoldFit``) the physical fit (b free)
    is drawn, and the depth line and T14 markers follow it; otherwise TLS's
    template model and values are used.
    """
    if ax is None:
        _, ax = pl.subplots()
    frac_depth = _get_frac_depth(tls_results)
    yline = 1.0 - frac_depth
    t14 = _as_values(tls_results.duration)
    period = _as_values(tls_results.period)
    t0 = _as_values(tls_results.T0)
    if not _has_tls_transit_fit(tls_results):
        return _no_tls_fit_panel(ax)
    t14_phase = t14 / period
    centre = 0.0  # mid-transit in phase; a fold fit may shift it
    # Clip to transit window before binning to avoid creating thousands of
    # empty bins for long-period planets (phase range = period, not just t14).
    phase_lo, phase_hi = _phase_window(0, t14_phase * 2, phase_xlim)
    folded_phase = fold_lc.time.value / period
    near_transit = (folded_phase >= phase_lo) & (folded_phase <= phase_hi)
    clipped_lc = fold_lc[near_transit]
    clipped_phase = folded_phase[near_transit]
    ax.scatter(
        clipped_phase,
        _as_values(clipped_lc.flux),
        c="k",
        alpha=0.5,
        label="_nolegend_",
        zorder=1,
    )

    # Determine even and odd transit masks. Check colnames, not hasattr:
    # hasattr evaluates lightkurve's cycle-based odd/even properties, which
    # raise ValueError (not AttributeError) on an empty light curve.
    if "even_mask" in clipped_lc.colnames:
        even_mask = _as_values(clipped_lc.even_mask)
        odd_mask = _as_values(clipped_lc.odd_mask)
    elif "time_original" in clipped_lc.colnames:
        t_orig = _as_values(clipped_lc.time_original)
        transit_n = np.round((t_orig - t0) / period).astype(int)
        even_mask = transit_n % 2 == 0
        odd_mask = ~even_mask
    else:
        even_mask = np.ones(len(clipped_lc), dtype=bool)
        odd_mask = np.zeros(len(clipped_lc), dtype=bool)

    # Force writeable deep copies; stacked boolean slices on the folded
    # LightCurve leave the underlying flux/time buffers non-writeable, which
    # breaks the in-place ufuncs used by LightCurve.bin() under numpy >= 2.0.
    # Strip non-numeric extra columns so aggregate_downsample doesn't choke
    # on string-typed columns carried by HLSP pipelines (QLP, TGLC, CDIPS).
    even_lc = _strip_for_bin(clipped_lc[even_mask].copy())
    odd_lc = _strip_for_bin(clipped_lc[odd_mask].copy())

    if len(even_lc) > 0:
        try:
            _plot_binned_phase_lc(
                even_lc,
                lambda t: t / period,
                bin_mins,
                ax,
                label="even transit",
                color="#1f77b4",
                marker="o",
                lw=2,
                markersize=markersize,
                zorder=2,
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Could not bin even-transit data: {e}")
    if len(odd_lc) > 0:
        try:
            _plot_binned_phase_lc(
                odd_lc,
                lambda t: t / period,
                bin_mins,
                ax,
                label="odd transit",
                color="#d62728",
                marker="o",
                lw=2,
                markersize=markersize,
                zorder=2,
            )
        except (ValueError, TypeError) as e:
            logger.warning(f"Could not bin odd-transit data: {e}")

    if fold_fit is not None:
        ax.plot(
            fold_fit.phase / period,
            fold_fit.model,
            "-k",
            lw=3,
            zorder=3,
            label=f"transit fit (b={fold_fit.b:.2f})",
        )
        yline = 1.0 - fold_fit.depth
        centre, t14_phase = fold_fit.dt0 / period, fold_fit.t14 / period
    elif (
        hasattr(tls_results, "model_lightcurve_model")
        and hasattr(tls_results, "model_lightcurve_time")
        and tls_results.model_lightcurve_model is not None
        and tls_results.model_lightcurve_time is not None
        # A degenerate TLS fit returns scalar NaN models (HD 114082).
        and np.size(tls_results.model_lightcurve_model) > 1
    ):
        model_time = _as_values(tls_results.model_lightcurve_time)
        model_flux = _as_values(tls_results.model_lightcurve_model)
        model_phase = ((model_time - t0 + 0.5 * period) % period) / period - 0.5
        sort_idx = np.argsort(model_phase)
        near_model = (model_phase[sort_idx] >= phase_lo) & (model_phase[sort_idx] <= phase_hi)
        ax.plot(
            model_phase[sort_idx][near_model],
            model_flux[sort_idx][near_model],
            "-k",
            lw=3,
            zorder=3,
            label="TLS model",
        )
    else:
        ax.plot(
            tls_results.model_folded_phase - 0.5,
            tls_results.model_folded_model,
            "-k",
            lw=3,
            zorder=3,
            label="TLS model",
        )
    ax.axhline(yline, 0, 1, lw=2, ls="--", c="k")
    ax.axvline(centre - t14_phase / 2, 0, 1, label="__nolegend__", c="k", ls="--")
    ax.axvline(centre + t14_phase / 2, 0, 1, label="__nolegend__", c="k", ls="--")
    ax.set_xlabel("Orbital Phase")
    ax.set_xlim(phase_lo, phase_hi)
    ax.legend()
    return ax


def plot_secondary_eclipse(
    flat_lc, tls_results, tmask, bin_mins=10, markersize=6, ax=None, phase_xlim=None
):
    if ax is None:
        _, ax = pl.subplots()
    if not _has_tls_transit_fit(tls_results):
        return _no_tls_fit_panel(ax)
    # mask transit and shift phase
    fold_lc2 = flat_lc[~tmask].fold(
        period=tls_results.period,
        epoch_time=tls_results.T0 + tls_results.period / 2,
        normalize_phase=True,
        wrap_phase=0.5,
    )
    half_phase = 0.5
    eclipse_phase = fold_lc2.time.value + half_phase
    frac_depth = _get_frac_depth(tls_results)
    yline = 1.0 - frac_depth
    t14 = tls_results.duration
    t14_phase = t14 / tls_results.period
    try:
        secthresh = compute_secthresh(fold_lc2, t14_phase)
    except (ValueError, ZeroDivisionError, IndexError) as e:
        logger.debug(f"Could not compute secondary eclipse threshold: {e}")
        secthresh = np.nan
    # Clip to eclipse window before binning to avoid thousands of empty bins
    phase_lo, phase_hi = _phase_window(half_phase, t14_phase * 2, phase_xlim)
    near_eclipse = (eclipse_phase >= phase_lo) & (eclipse_phase <= phase_hi)
    clipped_lc2 = fold_lc2[near_eclipse]
    clipped_phase = eclipse_phase[near_eclipse]
    ax.scatter(
        clipped_phase,
        _as_values(clipped_lc2.flux),
        c="k",
        alpha=0.5,
        label="_nolegend_",
        zorder=1,
    )
    ax.axhline(
        yline,
        0,
        1,
        lw=2,
        label=f"TLS depth={(1 - yline) * 1e3:.2f} ppt",
        c="k",
        ls="--",
    )
    ax.axvline(half_phase - t14_phase / 2, 0, 1, label="__nolegend__", c="k", ls="--")
    ax.axvline(half_phase + t14_phase / 2, 0, 1, label="__nolegend__", c="k", ls="--")
    try:
        if len(clipped_lc2) > 0:
            _plot_binned_phase_lc(
                clipped_lc2,
                lambda t: t + half_phase,
                bin_mins,
                ax,
                marker="o",
                markersize=markersize,
                lw=2,
                label=f"sec_eclipse_thresh={secthresh * 1e3:.2f} ppt",
                zorder=2,
            )
    except (ValueError, TypeError) as e:
        logger.warning(f"Could not bin secondary eclipse data: {e}")
    ax.set_xlabel("Orbital Phase")
    ax.set_xlim(phase_lo, phase_hi)
    ax.legend()
    return ax


def plot_periodogram(
    lc,
    method: str = "lombscargle",
    toi_period: float = None,
    period_min: float = 0.1,
    period_max: float = None,
    verbose: bool = True,
    ax: pl.axis = None,
) -> Tuple:
    """ """
    if ax is None:
        _, ax = pl.subplots()
    baseline = int(lc.time.value[-1] - lc.time.value[0])
    if period_max is None:
        period_max = baseline / 2.0
    pg = lc.to_periodogram(
        method=method,
        # minimum_period=0.5,
        maximum_period=period_max,
        # minimum_frequency = 2.0,
        # maximum_frequency = 1/period_max
    )
    # plot periodogram
    pg.plot(ax=ax, view="period", color="black", lw=0.5, label="__nolegend__")
    # mark best period
    best_period = pg.period_at_max_power.value
    label = f"best={best_period:.3f}"
    ax.axvline(best_period, alpha=0.4, lw=6, label=label)
    if toi_period is not None:
        label = f"TOI={toi_period:.3f}"
        ax.axvline(toi_period, alpha=0.4, lw=2, c="red", label=label)
    # mark harmonics
    for i in range(2, 10):
        higher_harmonics = i * best_period
        if period_min <= higher_harmonics <= period_max:
            ax.axvline(higher_harmonics, alpha=0.4, lw=1, linestyle="dashed")
        lower_harmonics = best_period / i
        if period_min <= lower_harmonics <= period_max:
            ax.axvline(lower_harmonics, alpha=0.4, lw=1, linestyle="dashed")
    if best_period < 2:
        ax.set_xscale("log")
    ax.set_ylabel("Lomb-Scargle Power")
    ax.set_xlabel("Rotation period [days]")
    xmin, _ = ax.get_xlim()
    ax.set_xlim(xmin, period_max)
    ax.legend(title="Prot peaks [d]")
    if verbose:
        logger.info(pg.show_properties())
    return pg


def plot_gls_periodogram(
    gls,
    toi_period: float = None,
    period_min: float = 0.1,
    period_max: float = None,
    offset: float = 0.1,
    N_peaks: int = 3,
    relative_height: float = 10,
    FAP_levels: List = [0.1, 0.01, 0.001],
    ax: pl.axis = None,
    verbose: bool = True,
) -> Tuple:
    """
    Based on:
    https://github.com/SLSkrzypinski/TESS_diagnosis
    """
    # from scipy.signal import find_peaks

    linestyles = [":", "dotted", "solid"]
    if ax is None:
        _, ax = pl.subplots()
    x = 1 / gls.freq

    if min(x) < period_min:
        period_min = min(x)
    if period_max is None:
        period_max = max(x)

    # idx = np.argsort(x)
    # x = x[idx]
    # y = gls.power[idx]
    y = gls.power
    power_levels = [[gls.powerLevel(i)] * len(x) for i in FAP_levels]
    best_period = gls.best["P"]

    # Find peaks
    # max_power = y.max()
    # peaks = find_peaks(y, height=max_power / relative_height)
    # # print(peaks)
    # peak_pos = peaks[0]
    # peak_pos = peak_pos[(x[peak_pos] < best_period - offset) | (x[peak_pos] > best_period + offset)]
    # peak_pos = peak_pos[
    #     (x[peak_pos] < best_period / 2 - offset) | (x[peak_pos] > best_period / 2 + offset)
    # ]
    # peak_pos = peak_pos[
    #     (x[peak_pos] < 2 * best_period - offset) | (x[peak_pos] > 2 * best_period + offset)
    # ]
    # while len(peak_pos) > N_peaks:
    #     peak_pos = np.delete(peak_pos, peak_pos.argmin())
    # peaks = x[peak_pos]
    # heights = y[peak_pos]

    # plot periodogram
    ax.plot(x, y, color="black", lw=0.5)
    # mark best period
    label = f"best={best_period:.3f}"
    ax.axvline(best_period, alpha=0.4, lw=6, label=label)
    if toi_period is not None:
        label = f"TOI={toi_period:.3f}"
        ax.axvline(toi_period, alpha=0.4, lw=2, c="red", label=label)
    # mark harmonics
    for i in range(2, 10):
        higher_harmonics = i * best_period
        if period_min <= higher_harmonics <= period_max:
            ax.axvline(higher_harmonics, alpha=0.4, lw=1, linestyle="dashed")
        lower_harmonics = best_period / i
        if period_min <= lower_harmonics <= period_max:
            ax.axvline(lower_harmonics, alpha=0.4, lw=1, linestyle="dashed")
    # mark FAP levels
    for i in range(len(FAP_levels)):
        label = f"FAP={max(FAP_levels)}" if i == np.argmax(FAP_levels) else None
        ax.plot(
            x,
            power_levels[i],
            linestyle=linestyles[i],
            linewidth=0.8,
            c="orange",
            label=label,
        )
    if best_period < 2:
        ax.set_xscale("log")
    ax.set_ylabel("Gen. Lomb-Scargle Power")
    ax.set_xlabel("Rotation period [days]")
    ax.set_xlim(period_min, period_max)
    ax.legend(title="Prot peaks [d]")
    return ax


def plot_tls(
    tls_results: dict,
    toi_period: float = None,
    period_min: float = 0.1,
    period_max: float = None,
    ax: pl.axis = None,
) -> pl.axis:
    if ax is None:
        _, ax = pl.subplots()
    if period_max is None:
        period_max = tls_results.get("Porb_max", 13)

    # plot periodogram
    ax.plot(tls_results.periods, tls_results.power, color="black", lw=0.5)
    # mark best period
    best_period = tls_results.period
    label = f"best={best_period:.3f}"
    ax.axvline(best_period, alpha=0.4, lw=6, label=label)
    if toi_period is not None:
        label = f"TOI={toi_period:.3f}"
        ax.axvline(toi_period, alpha=0.4, lw=2, c="red", label=label)
    # mark harmonics
    for i in range(2, 10):
        higher_harmonics = i * best_period
        if period_min <= higher_harmonics <= period_max:
            ax.axvline(higher_harmonics, alpha=0.4, lw=1, linestyle="dashed")
        lower_harmonics = best_period / i
        if period_min <= lower_harmonics <= period_max:
            ax.axvline(lower_harmonics, alpha=0.4, lw=1, linestyle="dashed")
    if best_period < 2:
        ax.set_xscale("log")
    ax.set_ylabel("Transit Least Squares SDE")
    ax.set_xlabel("Orbital Period [days]")
    ax.set_xlim(period_min, period_max)
    # do not show negative SDE
    y1, y2 = ax.get_ylim()
    y1 = 0 if y1 < 0 else y1
    ax.set_ylim(y1, y2)
    ax.legend(title="Porb peaks [d]")
    return ax


def plot_tpf(tpf, aperture_mask="pipeline", ax=None) -> pl.axis:
    if ax is None:
        _, ax = pl.subplots()
    tpf.plot(
        ax=ax,
        aperture_mask=aperture_mask,
        mask_color="red",
        show_colorbar=False,
    )
    ax.set_title("")
    return ax


def plot_dss_image(hdu, cmap="gray", contrast=0.5, coord_format="dd:mm:ss", ax=None):
    """
    Plot output of get_dss_data:
    hdu = get_dss_data(ra, dec)
    """
    data, header = hdu.data, hdu.header
    interval = ZScaleInterval(contrast=contrast)
    zmin, zmax = interval.get_limits(data)

    if ax is None:
        fig = pl.figure(constrained_layout=True)
        ax = fig.add_subplot(projection=WCS(header))
    ax.imshow(data, vmin=zmin, vmax=zmax, cmap=cmap)
    ax.set_xlabel("RA")
    ax.set_ylabel("DEC", y=0.9)
    title = f"{header['SURVEY']} ({header['FILTER']})\n"
    title += f"{header['DATE-OBS'][:10]}"
    ax.set_title(title)
    # set RA from hourangle to degree
    if hasattr(ax, "coords"):
        ax.coords[1].set_major_formatter(coord_format)
        ax.coords[0].set_major_formatter(coord_format)
    return ax


def plot_aperture_outline(
    img,
    mask,
    ax=None,
    imgwcs=None,
    cmap="viridis",
    color_aper="C6",
    figsize=None,
):
    """
    see https://github.com/rodluger/everest/blob/master/everest/standalone.py
    """
    interval = ZScaleInterval(contrast=0.5)
    ny, nx = mask.shape
    contour = np.zeros((ny, nx))
    contour[np.where(mask)] = 1
    contour = np.pad(contour, 1, PadWithZeros)
    highres = zoom(contour, 100, order=0, mode="nearest")
    extent = np.array([-1, nx, -1, ny])

    if ax is None:
        fig, ax = pl.subplots(subplot_kw={"projection": imgwcs}, figsize=figsize)
        ax.set_xlabel("RA")
        ax.set_ylabel("Dec")
    _ = ax.contour(
        highres,
        levels=[0.5],
        linewidths=[3],
        extent=extent,
        origin="lower",
        colors=color_aper,
    )
    zmin, zmax = interval.get_limits(img)
    ax.matshow(img, origin="lower", cmap=cmap, vmin=zmin, vmax=zmax, extent=extent)
    # verts = cs.allsegs[0][0]
    return ax


def plot_gaia_sources_on_tpf(
    tpf,
    target_gaiaid,
    gaia_sources=None,
    sap_mask="pipeline",
    depth=None,
    kmax=1,
    dmag_limit=8,
    fov_rad=None,
    cmap="viridis",
    figsize=None,
    ax=None,
    invert_xaxis=False,
    invert_yaxis=False,
    pix_scale=TESS_pix_scale,
    verbose=True,
    **mask_kwargs,
):
    """
    plot Gaia sources brighter than dmag_limit; only annotated with starids
    are those that are bright enough to cause reproduce the transit depth;
    starids are in increasing separation

    dmag_limit : float
        maximum delta mag to consider; computed based on depth if None

    TODO: correct for proper motion difference between
    survey image and Gaia catalog positions
    """
    if verbose:
        logger.info("Plotting nearby Gaia sources on tpf.")
    img = np.nanmedian(tpf.flux, axis=0)
    # make aperture mask
    mask = parse_aperture_mask(tpf, sap_mask=sap_mask, **mask_kwargs)

    ax = plot_aperture_outline(img, mask=mask, imgwcs=tpf.wcs, figsize=figsize, cmap=cmap, ax=ax)
    ny, nx = tpf.shape[1:]
    if fov_rad is None:
        diag = np.sqrt(nx**2 + ny**2)
        fov_rad = (0.4 * diag * pix_scale).to(u.arcmin).round(0)

    if gaia_sources is None:
        if verbose:
            logger.info("Querying Gaia sources around the target.")
        target_coord = SkyCoord(
            ra=tpf.get_header()["RA_OBJ"],
            dec=tpf.get_header()["DEC_OBJ"],
            unit="deg",
        )
        gaia_sources = query_field(target_coord, fov_rad)
    # find sources within mask
    # target is assumed to be the first row
    idx = gaia_sources["source_id"].astype(int).isin([target_gaiaid])
    if idx.sum() == 0:
        target_gmag = gaia_sources["phot_g_mean_mag"].min()
    else:
        target_gmag = gaia_sources.loc[idx, "phot_g_mean_mag"].values[0]
    # sources_inside_aperture = []
    if depth is not None:
        # compute delta mag limit given transit depth
        dmag_limit = np.log10(kmax / depth - 1) if dmag_limit is None else dmag_limit

        # get min_gmag inside mask
        ra, dec = gaia_sources[["ra", "dec"]].values.T
        pix_coords = tpf.wcs.all_world2pix(np.c_[ra, dec], 0)
        contour_points = find_contours(mask, level=0.1)[0]
        isinside = [is_point_inside_mask(contour_points, pix) for pix in pix_coords]
        # sources_inside_aperture.append(isinside)
        min_gmag = gaia_sources.loc[isinside, "phot_g_mean_mag"].min()
        if (target_gmag - min_gmag) != 0:
            logger.warning(
                f"target Gmag={target_gmag:.2f} is not the brightest "
                f"within aperture (Gmag={min_gmag:.2f})"
            )
    else:
        min_gmag = gaia_sources.phot_g_mean_mag.min()  # brightest
        dmag_limit = gaia_sources.phot_g_mean_mag.max() if dmag_limit is None else dmag_limit
    base_ms = 128.0  # base marker size
    starid = 1
    # if very crowded, plot only top N
    gmags = gaia_sources.phot_g_mean_mag
    dmags = gmags - target_gmag
    rank = np.argsort(dmags.values)
    for row in gaia_sources.itertuples(index=False):
        # FIXME: why some indexes are missing?
        ra, dec, gmag, id = (row.ra, row.dec, row.phot_g_mean_mag, row.source_id)
        dmag = gmag - target_gmag
        pix = tpf.wcs.all_world2pix(np.c_[ra, dec], 0)[0]
        contour_points = find_contours(mask, level=0.1)[0]

        color, alpha = "red", 1.0
        # change marker color and transparency based on location & dmag
        if is_point_inside_mask(contour_points, pix):
            if target_gaiaid is not None and int(id) == int(target_gaiaid):
                # plot x on target
                ax.plot(
                    pix[1],
                    pix[0],
                    marker="x",
                    ms=base_ms / 16,
                    c="k",
                    zorder=3,
                )
            if depth is not None:
                # compute flux ratio with respect to brightest star
                gamma = 1 + 10 ** (0.4 * (min_gmag - gmag))
                if depth > kmax / gamma:
                    # orange if flux is insignificant
                    color = "C1"
        else:
            # outside aperture
            color, alpha = "C1", 0.5

        ax.scatter(
            pix[1],
            pix[0],
            s=base_ms / 2**dmag,  # fainter -> smaller
            c=color,
            alpha=alpha,
            zorder=2,
            edgecolor=None,
        )
        # choose which star to annotate
        if len(gmags) < 20:
            # sparse: annotate all
            ax.text(pix[1], pix[0], str(starid), color="white", zorder=100)
        elif len(gmags) > 50:
            # crowded: annotate only 15 smallest dmag ones
            if rank[starid - 1] < 15:
                ax.text(pix[1], pix[0], str(starid), color="white", zorder=100)
            elif (color == "red") & (dmag < dmag_limit):
                # plot if within aperture and significant source of dilution
                ax.text(pix[1], pix[0], str(starid), color="white", zorder=100)
        elif color == "red":
            # neither sparse nor crowded
            # annotate if inside aperture
            ax.text(pix[1], pix[0], str(starid), color="white", zorder=100)
        starid += 1
    # Make legend with 4 sizes representative of delta mags
    dmags = dmags[dmags < dmag_limit]
    dmags = pd.cut(dmags, 3, retbins=True)[1] if len(dmags) else []
    for dmag in dmags:
        size = base_ms / 2**dmag
        # -1, -1 is outside the fov
        # dmag = 0 if float(dmag)==0 else 0
        ax.scatter(
            -1,
            -1,
            s=size,
            c="red",
            alpha=0.6,
            edgecolor=None,
            zorder=10,
            clip_on=True,
            label=r"$\Delta m= $" + f"{dmag:.1f}",
        )
    ax.legend(fancybox=True, framealpha=0.5)
    # set img limits
    xdeg = (nx * pix_scale).to(u.arcmin)
    ydeg = (ny * pix_scale).to(u.arcmin)
    # orient such that north is up; east is left
    if invert_yaxis:
        # ax.invert_yaxis()  # increasing upward
        raise NotImplementedError()
    if invert_xaxis:
        # ax.invert_xaxis() #decresing rightward
        raise NotImplementedError()
    if hasattr(ax, "coords"):
        ax.coords[0].set_major_formatter("dd:mm")
        ax.coords[1].set_major_formatter("dd:mm")
    pl.setp(ax, xlim=(0, nx), ylim=(0, ny), xlabel=f"({xdeg:.2f} x {ydeg:.2f})")
    return ax


_SIMBAD_OTYPE_LABELS = None


def _load_simbad_otype_labels():
    """Map SIMBAD otype codes to condensed labels.

    SIMBAD returns short otype codes (e.g. ``"EB*"``, ``"*"``), but the
    bundled ``data/simbad_obj_types.csv`` maps these to readable condensed
    labels (e.g. ``"EclBin"``, ``"Star"``). Returns ``{code: label}``; an
    empty dict if the CSV can't be read, in which case callers fall back to
    the raw code. Cached after first load.
    """
    global _SIMBAD_OTYPE_LABELS
    if _SIMBAD_OTYPE_LABELS is not None:
        return _SIMBAD_OTYPE_LABELS
    labels = {}
    try:
        csv_path = pkg_resources.files("quicklook").joinpath("data", "simbad_obj_types.csv")
        df = pd.read_csv(csv_path)
        for code, label in zip(df["Id"].astype(str), df["Label"].astype(str)):
            code, label = code.strip(), label.strip()
            if code and label and label.lower() != "nan":
                labels[code] = label
    except Exception as e:  # missing/corrupt CSV must not break plotting
        logger.warning(f"Could not load SIMBAD otype labels: {e}")
    _SIMBAD_OTYPE_LABELS = labels
    return labels


def _simbad_radec_deg(df, ra_col, dec_col):
    """Return SIMBAD ra/dec columns as float degrees.

    astroquery returns ra/dec either as numeric degrees (newer versions) or
    as sexagesimal strings (older versions); handle both.
    """
    ra_vals = df[ra_col]
    dec_vals = df[dec_col]
    if np.issubdtype(ra_vals.dtype, np.number):
        return ra_vals.astype(float).to_numpy(), dec_vals.astype(float).to_numpy()
    coords = SkyCoord(ra_vals.tolist(), dec_vals.tolist(), unit=(u.hourangle, u.deg))
    return coords.ra.deg, coords.dec.deg


def query_simbad_region(
    target_coord,
    radius=3 * u.arcmin,
    exclude_otypes=("Star",),
    verbose=True,
):
    """Cone-search SIMBAD for objects around a sky position.

    Parameters
    ----------
    target_coord : astropy.coordinates.SkyCoord
        center of the cone search
    radius : astropy.units.Quantity
        search radius (default 3 arcmin)
    exclude_otypes : tuple of str
        object types to drop from the result (default drops plain ``"Star"``)
    verbose : bool
        log progress

    Returns
    -------
    pandas.DataFrame or None
        columns ``main_id``, ``ra``, ``dec`` (deg), ``otype``; ``None`` when
        the query failed, returned nothing, or everything was excluded.

    See also: https://simbad.cds.unistra.fr/guide/otypes.htx
    """
    from astroquery.simbad import Simbad

    simbad = Simbad()
    try:
        simbad.add_votable_fields("otype")
    except Exception:  # field already present / version differences
        pass
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = simbad.query_region(target_coord, radius=radius)
    except Exception as e:  # network/parse errors must not break the plot
        logger.warning(f"SIMBAD region query failed: {e}")
        return None
    if result is None or len(result) == 0:
        return None

    df = result.to_pandas()
    cols = {c.lower(): c for c in df.columns}
    ra_col, dec_col = cols.get("ra"), cols.get("dec")
    otype_col, id_col = cols.get("otype"), cols.get("main_id")
    if ra_col is None or dec_col is None or otype_col is None:
        logger.warning(f"Unexpected SIMBAD columns: {list(df.columns)}")
        return None

    ra_deg, dec_deg = _simbad_radec_deg(df, ra_col, dec_col)
    # SIMBAD returns short codes (e.g. "EB*"); translate to condensed labels
    # (e.g. "EclBin"), falling back to the raw code when unmapped.
    code = df[otype_col].astype(str).str.strip()
    label_map = _load_simbad_otype_labels()
    otype_label = code.map(lambda c: label_map.get(c, c))
    out = pd.DataFrame(
        {
            "main_id": df[id_col].astype(str) if id_col else "",
            "ra": ra_deg,
            "dec": dec_deg,
            "otype": otype_label,
        }
    )
    # plot all otypes except the excluded ones (matched on the readable label,
    # e.g. drop plain "Star")
    out = out[~out["otype"].isin(set(exclude_otypes))].reset_index(drop=True)
    if verbose:
        logger.info(
            f"SIMBAD returned {len(out)} object(s) within {radius} (excluding {exclude_otypes})."
        )
    return out if len(out) else None


def plot_gaia_sources_on_survey(
    tpf,
    target_gaiaid,
    hdu=None,
    gaia_sources=None,
    fov_rad=None,
    depth=0.0,
    kmax=1.0,
    sap_mask="pipeline",
    survey="dss1",
    ax=None,
    show_simbad=True,
    simbad_radius=3 * u.arcmin,
    color_aper="C0",  # pink
    figsize=None,
    invert_xaxis=False,
    invert_yaxis=False,
    pix_scale=TESS_pix_scale,
    verbose=True,
    **mask_kwargs,
):
    """Plot (superpose) Gaia sources on archival image

    Parameters
    ----------
    target_coord : astropy.coordinates
        target coordinate
    gaia_sources : pd.DataFrame
        gaia sources table
    fov_rad : astropy.unit
        FOV radius
    survey : str
        image survey
    verbose : bool
        print texts
    ax : axis
        subplot axis
    color_aper : str
        aperture outline color (default=C6)
    kwargs : dict
        keyword arguments for aper_radius, percentile
    Returns
    -------
    ax : axis
        subplot axis

    TODO: correct for proper motion difference between
    survey image and Gaia catalog positions
    """
    errmsg = f"{survey} not in {list(dss_description.keys())}"
    assert survey in list(dss_description.keys()), errmsg
    if verbose:
        logger.info("Plotting nearby Gaia sources on survey image.")
    ny, nx = tpf.flux.shape[1:]
    if fov_rad is None:
        diag = np.sqrt(nx**2 + ny**2)
        fov_rad = (0.4 * diag * pix_scale).to(u.arcmin).round(2)
    target_coord = SkyCoord(ra=tpf.ra * u.deg, dec=tpf.dec * u.deg)
    if gaia_sources is None:
        if verbose:
            logger.info("Querying Gaia sources around the target.")
        gaia_sources = query_field(target_coord, fov_rad)
    # make aperture mask
    mask = parse_aperture_mask(tpf, sap_mask=sap_mask, **mask_kwargs)
    maskhdr = tpf.hdu[2].header
    # make aperture mask outline
    contour = np.zeros((ny, nx))
    contour[np.where(mask)] = 1
    contour = np.pad(contour, 1, PadWithZeros)
    highres = zoom(contour, 100, order=0, mode="nearest")
    extent = np.array([-1, nx, -1, ny])

    if verbose:
        logger.info(f"Querying {survey} ({fov_rad:.2f} x {fov_rad:.2f}) archival image...")
    # -----------create figure---------------#
    if (ax is None) or (hdu is None):
        # get img hdu for subplot projection
        try:
            hdu = get_dss_data(
                ra=target_coord.ra.deg,
                dec=target_coord.dec.deg,
                survey=survey,
                width=fov_rad.value,
                height=fov_rad.value,
            )
        except (OSError, ValueError, KeyError) as e:
            raise FileNotFoundError("Survey image not available") from e
        fig = pl.figure(figsize=figsize)
        # define scaling in projection
        ax = fig.add_subplot(111, projection=WCS(hdu.header))
    # plot survey img
    ax.imshow(hdu.data, cmap="Greys", origin="lower")
    ax.set(xlabel="RA", ylabel="DEC")
    imgwcs = WCS(hdu.header)
    mx, my = hdu.data.shape
    # plot mask
    _ = ax.contour(
        highres,
        levels=[0.5],
        extent=extent,
        origin="lower",
        linewidths=[3],
        colors=color_aper,
        transform=ax.get_transform(WCS(maskhdr)),
    )
    idx = gaia_sources["source_id"].astype(int).isin([target_gaiaid])
    if idx.sum() == 0:
        target_gmag = gaia_sources["phot_g_mean_mag"].min()
    else:
        target_gmag = gaia_sources.loc[idx, "phot_g_mean_mag"].values[0]

    for row in gaia_sources.itertuples(index=False):
        marker, s = "o", 100
        r, d, mag, id = (row.ra, row.dec, row.phot_g_mean_mag, row.source_id)
        pix = imgwcs.all_world2pix(np.c_[r, d], 0)[0]
        if target_gaiaid is None or int(id) != int(target_gaiaid):
            gamma = 1 + 10 ** (0.4 * (mag - target_gmag))
            if depth > kmax / gamma:
                # too deep to have originated from secondary star
                edgecolor = "C1"
                alpha = 1  # 0.5
            else:
                # possible NEBs
                edgecolor = "C3"
                alpha = 1
        else:
            s = 200
            edgecolor = "C2"
            marker = "s"
            alpha = 1
        ax.scatter(
            pix[0],
            pix[1],
            marker=marker,
            s=s,
            edgecolor=edgecolor,
            alpha=alpha,
            facecolor="none",
        )
    # ----- overplot nearby non-stellar SIMBAD objects -----
    if show_simbad:
        simbad_objs = query_simbad_region(target_coord, radius=simbad_radius, verbose=verbose)
        n_shown = 0
        if simbad_objs is not None:
            ny_img, nx_img = hdu.data.shape
            for _, row in simbad_objs.iterrows():
                pix = imgwcs.all_world2pix(np.c_[row["ra"], row["dec"]], 0)[0]
                x, y = pix[0], pix[1]
                # skip objects that fall outside the archival image FOV
                if not (0 <= x < nx_img and 0 <= y < ny_img):
                    continue
                ax.scatter(
                    x,
                    y,
                    marker="x",
                    s=60,
                    c="C9",
                    linewidths=1.5,
                    alpha=0.9,
                    zorder=5,
                )
                ax.annotate(
                    row["otype"],
                    xy=(x, y),
                    xytext=(5, 5),
                    textcoords="offset points",
                    fontsize=8,
                    color="magenta",
                    zorder=5,
                )
                n_shown += 1
        if n_shown > 0:
            logger.info(
                f"Overplotted {n_shown} SIMBAD object(s) within the archival "
                "image FOV. For description of Simbad object types, see "
                "https://simbad.cds.unistra.fr/Pages/guide/otypes.htx"
            )
        else:
            logger.info("No SIMBAD objects detected within the archival image FOV.")
    # orient such that north is up; left is east
    if invert_yaxis:
        # ax.invert_yaxis()
        raise NotImplementedError()
    if invert_xaxis:
        # ax.invert_xaxis()
        raise NotImplementedError()
    if hasattr(ax, "coords"):
        ax.coords[0].set_major_formatter("dd:mm")
        ax.coords[1].set_major_formatter("dd:mm")
    # set img limits
    pl.setp(
        ax,
        xlim=(0, mx),
        ylim=(0, my),
    )
    ax.set_title(
        f"{survey.upper()} survey (FOV={fov_rad.value:.2g}' x {fov_rad.value:.2g}')",
        y=0.99,
    )
    return ax


def get_dss_data(
    ra,
    dec,
    survey="poss2ukstu_red",
    plot=False,
    height=1,
    width=1,
    epoch="J2000",
    cache=True,
):
    """
    Digitized Sky Survey (DSS)
    http://archive.stsci.edu/cgi-bin/dss_form
    Parameters
    ----------
    survey : str
        (default=poss2ukstu_red) see `dss_description`
    height, width : float
        image cutout height and width [arcmin]
    epoch : str
        default=J2000
    cache : bool or str
        cache the downloaded FITS in astropy's download cache
        (``~/.astropy/cache``, scoped by ``pkgname="quicklook"``) so repeated
        queries for the same target hit disk instead of the STScI server.
        Pass ``cache="update"`` to force a re-download (e.g. on overwrite).
    Returns
    -------
    hdu
    """
    survey_list = list(dss_description.keys())
    if survey not in survey_list:
        raise ValueError(f"{survey} not in:\n{survey_list}")
    base_url = "https://archive.stsci.edu/cgi-bin/dss_search?v="
    url = f"{base_url}{survey}&r={ra}&d={dec}&e={epoch}&h={height}&w={width}"
    url += "&f=fits&c=none&s=on&fov=NONE&v3"
    try:
        # The full URL encodes survey + coords + size, so it doubles as the
        # cache key; astropy handles concurrency-safe writes and integrity.
        path = download_file(url, cache=cache, pkgname="quicklook", show_progress=False)
        hdulist = fits.open(path)
        hdu = hdulist[0]
        if plot:
            _ = plot_dss_image(hdu)
        return hdu
    except OSError as e:
        logger.warning(f"survey={survey} image is likely unavailable: {e}")
        return None


def plot_archival_images(
    ra,
    dec,
    survey1="dss1",
    survey2="ps1",  # "poss2ukstu_red",
    filter="i",
    fp1=None,
    fp2=None,
    height=1,
    width=1,
    cmap="gray",
    reticle=True,
    grid=True,
    color="red",
    contrast=0.5,
    fontsize=14,
    coord_format="dd:mm:ss",
    return_baseline=False,
):
    """
    Plot two archival images
    See e.g.
    https://s3.amazonaws.com/aasie/images/1538-3881/159/3/100/ajab5f15f2_hr.jpg
    Uses reproject to have identical fov:
    https://reproject.readthedocs.io/en/stable/

    Parameters
    ----------
    ra, dec : float
        target coordinates in degrees
    survey1, survey2 : str
        survey from which the images will come from
    fp1, fp2 : path
        filepaths if the images were downloaded locally
    height, width
        fov of view in arcmin (default=1')
    filter : str
        (g,r,i,z,y) filter if survey = PS1
    cmap : str
        colormap (default='gray')
    reticle : bool
        plot circle to mark the original position of target in survey1
    color : str
        default='red'
    contrast : float
        ZScale contrast
    Notes:
    ------
    Account for space motion:
    https://docs.astropy.org/en/stable/coordinates/apply_space_motion.html

    The position offset can be computed as:
    ```
    import numpy as np
    pm = np.hypot(pmra, pmdec) #mas/yr
    offset = pm*baseline_year/1e3
    ```
    """
    pl.rcParams["font.size"] = fontsize
    pl.rcParams["xtick.labelsize"] = fontsize

    if (survey1 == "ps1") or (survey2 == "ps1"):
        try:
            import panstarrs3 as p3

            fov = np.hypot(width, height) * u.arcmin
            ps = p3.Panstarrs(
                ra=ra,
                dec=dec,
                fov=fov.to(u.arcsec),
                format="fits",
                color=False,
            )
            img, hdr = ps.get_fits(filter=filter, verbose=False)
        except ImportError:
            raise ModuleNotFoundError("pip install git+https://github.com/jpdeleon/panstarrs3.git")

    # poss1
    if fp1 is not None and fp2 is not None:
        hdu1 = fits.open(fp1)[0]
        hdu2 = fits.open(fp2)[0]
    else:
        if survey1 == "ps1":
            hdu1 = fits.open(ps.get_url()[0])[0]
            hdu1.header["DATE-OBS"] = Time(hdu1.header["MJD-OBS"], format="mjd").strftime(
                "%Y-%m-%d"
            )
            hdu1.header["FILTER"] = hdu1.header["FPA.FILTER"].split(".")[0]
            hdu1.header["SURVEY"] = "Panstarrs1"
        else:
            hdu1 = get_dss_data(ra, dec, height=height, width=width, survey=survey1)
        if survey2 == "ps1":
            hdu2 = fits.open(ps.get_url()[0])[0]
            hdu2.header["DATE-OBS"] = Time(hdu2.header["MJD-OBS"], format="mjd").strftime(
                "%Y-%m-%d"
            )
            hdu2.header["FILTER"] = hdu2.header["FPA.FILTER"].split(".")[0]
            hdu2.header["SURVEY"] = "Panstarrs1"
        else:
            hdu2 = get_dss_data(ra, dec, height=height, width=width, survey=survey2)
    try:
        from reproject import reproject_interp
    except ImportError:
        raise ModuleNotFoundError("pip install reproject")

    projected_img, footprint = reproject_interp(hdu2, hdu1.header)

    fig = pl.figure(figsize=(10, 5), constrained_layout=False)
    interval = ZScaleInterval(contrast=contrast)

    # data1 = hdu1.data
    header1 = hdu1.header
    ax1 = fig.add_subplot("121", projection=WCS(header1))
    _ = plot_dss_image(hdu1, cmap=cmap, contrast=contrast, coord_format=coord_format, ax=ax1)
    if reticle:
        c = Circle(
            (ra, dec),
            0.001,
            edgecolor=color,
            facecolor="none",
            lw=2,
            transform=ax1.get_transform("fk5"),
        )
        ax1.add_patch(c)
    filt1 = hdu1.header["FILTER"] if hdu1.header["FILTER"] is not None else survey1.split("_")[1]
    title = f"{header1['SURVEY']} ({filt1})\n"
    title += f"{header1['DATE-OBS'][:10]}"
    ax1.set_title(title)
    # set RA from hourangle to degree
    if hasattr(ax1, "coords"):
        ax1.coords[0].set_major_formatter(coord_format)
        ax1.coords[1].set_major_formatter(coord_format)

    # recent
    data2, header2 = hdu2.data, hdu2.header
    ax2 = fig.add_subplot("122", projection=WCS(header1))
    # _ = plot_dss_image(hdu2, ax=ax2)
    zmin, zmax = interval.get_limits(data2)
    ax2.imshow(projected_img, origin="lower", vmin=zmin, vmax=zmax, cmap=cmap)
    if reticle:
        c = Circle(
            (ra, dec),
            0.001,
            edgecolor=color,
            facecolor="none",
            lw=2,
            transform=ax2.get_transform("fk5"),
        )
        ax2.add_patch(c)
        # ax2.scatter(ra, dec, 'r+')
    filt2 = hdu2.header["FILTER"] if hdu2.header["FILTER"] is not None else survey2.split("_")[1]
    ax2.coords["dec"].set_axislabel_position("r")
    ax2.coords["dec"].set_ticklabel_position("r")
    ax2.coords["dec"].set_axislabel("DEC")
    ax2.set_xlabel("RA")
    title = f"{header2['SURVEY']} ({filt2})\n"
    title += f"{header2['DATE-OBS'][:10]}"
    ax2.set_title(title)
    # set RA from hourangle to degree
    if hasattr(ax2, "coords"):
        ax2.coords[0].set_major_formatter(coord_format)
        ax2.coords[1].set_major_formatter(coord_format)

    if grid:
        [ax.grid(True) for ax in fig.axes]
    fig.tight_layout(rect=[0, 0.03, 0.5, 0.9])
    fig.suptitle(".", y=0.995)
    fig.tight_layout()
    if return_baseline:
        baseline = int(header2["DATE-OBS"][:4]) - int(header1["DATE-OBS"][:4])
        return fig, baseline
    else:
        return fig
