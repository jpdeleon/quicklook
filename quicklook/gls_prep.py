"""Keep the GLS rotation search fast on long, densely sampled light curves.

The GLS cost is (number of points) x (number of trial frequencies). The grid
step is 1 / (baseline x ofac), so a stitched multi-year 2-min light curve
gives ~1e5-1e6 points times ~1e5 frequencies: tens of minutes to hours per
call, and ``TessQuickLook`` calls GLS several times per run. Rotation signals
are slow and their peaks broad, so neither the full cadence nor 10x
oversampling buys anything:

* ``bin_for_gls`` averages the light curve into 30-min bins (cadences already
  that long or longer are left alone). Nyquist at 30 min is 1 h, far below the
  0.1 d shortest trial period.
* ``capped_oversampling`` lowers the oversampling factor so the grid has at
  most ``GLS_MAX_FREQUENCIES`` points, never below 1 (one point per
  independent frequency). Single-sector grids are unchanged.
"""

from __future__ import annotations

import numpy as np

GLS_BIN_DAYS = 30.0 / 1440.0
GLS_MAX_FREQUENCIES = 50_000
GLS_DEFAULT_OFAC = 10.0


def bin_for_gls(time, flux, flux_err=None, width: float = GLS_BIN_DAYS):
    """Average ``(time, flux[, flux_err])`` into bins of ``width`` days.

    Finite measurements with positive errors are inverse-variance weighted.
    The bin error is the inverse square root of the total weight (``None`` stays
    ``None``). Light curves whose median cadence is already at least the
    bin width are returned (finite points only) without binning.
    """
    time = np.asarray(time, dtype=float)
    flux = np.asarray(flux, dtype=float)
    err = None if flux_err is None else np.asarray(flux_err, dtype=float)
    good = np.isfinite(time) & np.isfinite(flux)
    if err is not None:
        valid_error = np.isfinite(err) & (err > 0)
        if np.any(good & valid_error):
            good &= valid_error
        else:
            err = None
    time, flux = time[good], flux[good]
    err = None if err is None else err[good]
    if time.size < 2:
        return time, flux, err
    order = np.argsort(time)
    time, flux = time[order], flux[order]
    err = None if err is None else err[order]
    if np.median(np.diff(time)) >= width * (1 - 1e-9):
        return time, flux, err

    _, idx, counts = np.unique(
        np.floor((time - time[0]) / width).astype(np.int64), return_inverse=True, return_counts=True
    )
    if err is not None:
        weights = 1.0 / err**2
        weight_sum = np.bincount(idx, weights)
        t_bin = np.bincount(idx, weights * time) / weight_sum
        f_bin = np.bincount(idx, weights * flux) / weight_sum
        return t_bin, f_bin, 1.0 / np.sqrt(weight_sum)
    t_bin = np.bincount(idx, weights=time) / counts
    f_bin = np.bincount(idx, weights=flux) / counts
    return t_bin, f_bin, None


def capped_oversampling(
    pbeg: float,
    pend: float,
    baseline: float,
    ofac: float = GLS_DEFAULT_OFAC,
    max_frequencies: int = GLS_MAX_FREQUENCIES,
) -> float:
    """Oversampling factor giving at most ``max_frequencies`` grid points.

    The grid spans 1/pend..1/pbeg with step 1 / (baseline x ofac), i.e.
    ``(1/pbeg - 1/pend) * baseline * ofac`` points. The result is never above
    ``ofac`` nor below 1.
    """
    n_independent = (1.0 / pbeg - 1.0 / pend) * baseline
    if not (np.isfinite(n_independent) and n_independent > 0):
        return ofac
    return float(max(1.0, min(ofac, max_frequencies / n_independent)))
