"""Project the optimal apertures of the fitted light curves onto a common sky frame."""

from pathlib import Path

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from astropy.visualization import ZScaleInterval
from loguru import logger
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np


def footprint(lc):
    """Read the selected-pixel bit in a local mission APERTURE extension."""
    meta = lc.meta
    label = next(
        (
            f"{name.title()} {meta[name]}"
            for name in ("SECTOR", "CAMPAIGN", "QUARTER", "FIELD")
            if meta.get(name) is not None
        ),
        "Unknown observation",
    )
    path = meta.get("FILENAME")
    if not isinstance(path, (str, Path)) or not Path(path).is_file():
        return label, None
    try:
        with fits.open(path) as hdus:
            hdu = hdus["APERTURE"]
            wcs = WCS(hdu.header).celestial
            if not wcs.has_celestial or hdu.data.ndim != 2:
                return label, None
            mask = (hdu.data & 2) != 0
            if not mask.any():
                return label, None
            # Trace exposed pixel edges, including holes and disconnected islands.
            padded = np.pad(mask, 1)
            edges = []
            for dy, dx, start, end in (
                (-1, 0, (-0.5, -0.5), (0.5, -0.5)),
                (1, 0, (-0.5, 0.5), (0.5, 0.5)),
                (0, -1, (-0.5, -0.5), (-0.5, 0.5)),
                (0, 1, (0.5, -0.5), (0.5, 0.5)),
            ):
                y, x = np.where(
                    mask & ~padded[1 + dy : 1 + dy + mask.shape[0], 1 + dx : 1 + dx + mask.shape[1]]
                )
                centers = np.column_stack((x, y))
                edges.append(centers[:, None, :] + np.array([start, end]))
            pixels = np.concatenate(edges)
            sky = wcs.pixel_to_world(pixels[..., 0], pixels[..., 1]).icrs
            return label, sky if np.isfinite(sky.cartesian.xyz).all() else None
    except (OSError, KeyError, TypeError, ValueError, AttributeError) as exc:
        logger.warning(f"Could not read aperture for {label}: {exc}")
        return label, None


def field_width(target, footprints):
    radii = [target.separation(sky).max().arcmin for _, sky in footprints if sky is not None]
    return 2 * max(1.5, max(radii, default=0) * 1.1) * u.arcmin


def plot_footprints(ax, target, footprints, width, hdu, sources, survey, simbad=None):
    """Draw registered pixel boundaries, or use a tangent plane if DSS is unavailable."""
    if hdu is None:
        frame = WCS(naxis=2)
        frame.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        frame.wcs.crval = [target.ra.deg, target.dec.deg]
        frame.wcs.crpix = [101, 101]
        scale = width.to_value(u.deg) / 200
        frame.wcs.cdelt = [-scale, scale]
        shape = (201, 201)
        title = "Sky apertures (archival image unavailable)"
    else:
        frame = WCS(hdu.header).celestial
        shape = hdu.data.shape
        lo, hi = ZScaleInterval().get_limits(hdu.data)
        ax.imshow(hdu.data, origin="lower", cmap="gray_r", vmin=lo, vmax=hi)
        title = survey.upper()
    handles = []
    for index, (label, sky) in enumerate(footprints):
        if sky is None:
            continue
        color = plt.get_cmap("tab20")(index % 20)
        ax.add_collection(
            LineCollection(
                np.stack(frame.world_to_pixel(sky), axis=-1), colors=[color], linewidths=1.2
            )
        )
        handles.append(Line2D([], [], color=color, label=label))
    missing = [label for label, sky in footprints if sky is None]
    if missing:
        logger.warning("Unavailable extraction masks: " + ", ".join(missing))
        title += f" · {len(missing)}/{len(footprints)} masks unavailable"
    ax.scatter(*frame.world_to_pixel(target), marker="+", color="cyan", label="Target")
    if sources is not None:
        stars = SkyCoord(sources.ra.to_numpy(), sources.dec.to_numpy(), unit="deg")
        ax.scatter(
            *frame.world_to_pixel(stars),
            facecolors="none",
            edgecolors="0.5",
            linewidths=0.4,
            s=10,
            alpha=0.5,
        )
        eb = sources[sources.frequency.notna()]
        if len(eb):
            stars = SkyCoord(eb.ra.to_numpy(), eb.dec.to_numpy(), unit="deg")
            ax.scatter(
                *frame.world_to_pixel(stars),
                facecolors="none",
                edgecolors="red",
                marker="o",
                label="Gaia DR4 EB",
            )
    else:
        title += " · Gaia unavailable"
    if simbad is not None:
        objects = SkyCoord(simbad.ra.to_numpy(), simbad.dec.to_numpy(), unit="deg")
        for x, y, kind in zip(*frame.world_to_pixel(objects), simbad.otype):
            if 0 <= x < shape[1] and 0 <= y < shape[0]:
                ax.plot(x, y, "x", color="magenta", markersize=4)
                ax.annotate(
                    kind,
                    (x, y),
                    xytext=(4, 4),
                    textcoords="offset points",
                    color="magenta",
                    fontsize=7,
                )
    handles.extend(ax.get_legend_handles_labels()[0])
    ax.legend(
        handles=handles,
        loc="lower left",
        numpoints=1,
        scatterpoints=1,
        fontsize=6,
        ncol=max(1, int(np.ceil(len(handles) / 6))),
    )
    ax.set(
        xlim=(-0.5, shape[1] - 0.5),
        ylim=(-0.5, shape[0] - 0.5),
        aspect="equal",
        xticks=[],
        yticks=[],
        title=title,
    )
