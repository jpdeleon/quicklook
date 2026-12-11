"""Native-cadence transit timing with a shared shape and a fixed rotation covariance."""

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from loguru import logger
from scipy import stats
from scipy.optimize import minimize, minimize_scalar
from transitleastsquares.gp import RotationBaseline

from .ttv import (
    DURATION_RANGE,
    INGRESS_FRACTION,
    TransitTime,
    _EDGE_FRACTION,
    _covered,
    _usable_tc_err,
    snr_threshold,
)

_MIN_POINTS = 10  # cadences needed for the light curve, the GP fit and each window
_FIT_ATTEMPTS = 2  # the first L-BFGS-B run plus one restart from where it stopped
# Lowest covariance scale a window may claim, as a quantile of chi2 / dof under the GP.
_SCALE_FLOOR_QUANTILE = 0.01
_WINDOW_MARGIN_DURATIONS = 2.5  # baseline beyond +-delta in each likelihood window


def integrated_trapezoid(time, center, duration, exposure):
    """Unit-depth trapezoid averaged analytically over centered exposures (days)."""
    x = time - center
    half = duration / 2
    ingress = INGRESS_FRACTION * duration

    def primitive(z):
        # Cumulative area, reflected around mid-transit to avoid cancellation in the wings.
        edge = np.clip(half - abs(z), 0, ingress)
        area = edge**2 / (2 * ingress) + np.maximum(half - abs(z) - ingress, 0)
        return np.where(z < 0, area, duration - ingress - area)

    return (primitive(x + exposure / 2) - primitive(x - exposure / 2)) / exposure


def folded_depth(time, flux, period, t0, duration, exposure):
    """Fit a single depth and constant continuum to the folded, flattened flux."""
    t, f = np.asarray(time, float), np.asarray(flux, float)
    phase = (t - t0 + period / 2) % period - period / 2
    use = np.isfinite(f) & (abs(phase) <= 1.5 * duration)
    if use.sum() < 2:
        return np.nan
    if exposure is None or not np.isfinite(exposure) or exposure <= 0:
        intervals = np.diff(np.unique(t[np.isfinite(t)]))
        if not intervals.size:
            return np.nan
        exposure = np.median(intervals)
    model = integrated_trapezoid(phase[use], 0, duration, exposure)
    design = np.column_stack((np.ones(len(model)), -model))
    coeff, _, rank, _ = np.linalg.lstsq(design, f[use], rcond=None)
    return coeff[1] / coeff[0] if rank == 2 and coeff[0] > 0 else np.nan


@dataclass
class _Window:
    epoch: int
    time: np.ndarray  # days relative to the predicted center
    flux: np.ndarray
    error: np.ndarray
    null: float


def _prepare(time, flux, error):
    time, flux, error = (np.asarray(a, float) for a in (time, flux, error))
    good = np.isfinite(time) & np.isfinite(flux) & (flux > 0)
    time, ix = np.unique(time[good], return_index=True)
    flux, error = flux[good][ix], error[good][ix]
    if len(time) < _MIN_POINTS:
        return time, flux, error
    scale = np.median(flux)
    flux, error = flux / scale, error / scale
    invalid = ~np.isfinite(error) | (error <= 0)
    if invalid.any():
        diff = np.diff(flux)
        scatter = 1.4826 * np.median(abs(diff - np.median(diff))) / np.sqrt(2)
        error[invalid] = np.median(error[~invalid]) if not invalid.all() else max(scatter, 1e-9)
    return time, flux, error


def _seed(w, cost, limit, duration, cadence, threshold):
    # At each center the likelihood is quadratic in depth. Profile depth
    # analytically to seed separated peaks across the entire timing window.
    best = None
    for shift in np.linspace(-limit, limit, max(5, int(np.ceil(24 * limit)) + 1)):
        if not _covered(w.time, shift * duration, duration, cadence):
            continue
        plus, minus = cost(w, 1, 1, shift), cost(w, -1, 1, shift)
        precision = plus + minus
        if precision > 0:
            depth = (minus - plus) / (2 * precision)
            snr = depth * np.sqrt(precision)
            if snr >= threshold and (best is None or snr > best[0]):
                best = snr, depth, shift
    return best


def _fit_shared_shape(windows, cost, start, limit):
    # Each epoch touches only the two shared shape parameters and its own center.
    # Differentiate these small blocks instead of re-evaluating all other windows.
    def objective(params):
        total = 0.0
        grad = np.zeros_like(params)
        for i, w in enumerate(windows, 2):
            columns = [0, 1, i]
            local = params[columns]
            value = cost(w, *local)
            total += value
            for column, step in zip(columns, np.eye(3) * 1e-5):
                grad[column] += (cost(w, *(local + step)) - cost(w, *(local - step))) / 2e-5
        return total, grad

    return minimize(
        objective,
        start,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0, None), DURATION_RANGE] + [(-limit, limit)] * len(windows),
        options={"ftol": 1e-12, "maxiter": 300},
    )


def _optimize(windows, cost, start, limit):
    """Shared-shape fit, restarted from where L-BFGS-B stopped if it did not converge.

    Central-difference gradients and a tight ftol can end a usable fit on a
    line-search failure or the iteration cap; a restart clears the curvature
    memory. Returns the last attempt, converged or not.
    """
    for _ in range(_FIT_ATTEMPTS):
        fit = _fit_shared_shape(windows, cost, start, limit)
        if fit.success:
            break
        start = fit.x
    return fit


class _Solution(NamedTuple):
    depth: float  # in units of the cost function's depth scale
    width: float  # in units of the input duration
    shifts: np.ndarray  # per-window centers, in units of the input duration
    variances: np.ndarray  # per-window center variances, same units squared


def _solve(windows, cost, baseline, start, limit):
    """Shared shape, centers and timing variances; ``(None, reason)`` on failure."""
    fit = _optimize(windows, cost, start, limit)
    if not fit.success:
        return None, (
            f"the shared-shape fit over {len(windows)} epochs did not converge "
            f"after {_FIT_ATTEMPTS} attempts ({fit.message})"
        )
    depth, width, shifts = fit.x[0], fit.x[1], fit.x[2:]
    variances = _timing_variances(windows, cost, baseline, depth, width, shifts)
    if variances is None:
        return None, "the timing information matrix is not positive definite"
    return _Solution(depth, width, shifts, np.asarray(variances)), None


def _window_half(delta, duration, period):
    """Half-width (days) of the likelihood window around each predicted center:
    +-delta plus ``_WINDOW_MARGIN_DURATIONS`` input durations of baseline, never
    reaching the next epoch's window."""
    return min(delta + _WINDOW_MARGIN_DURATIONS * duration, period / 2)


def _windows(time, flux, error, centers, half, baseline):
    """Yield a _Window, with its no-transit log likelihood, per covered center."""
    for n, center in centers:
        region = slice(*np.searchsorted(time, [center - half, center + half]))
        t, y, dy = time[region] - center, flux[region], error[region]
        if len(t) >= _MIN_POINTS:
            # Window-local upper clipping preserves dips and the original cadence gaps.
            median = np.median(y)
            scatter = 1.4826 * np.median(abs(y - median))
            keep = y <= median + 6 * np.maximum(scatter, dy)
            t, y, dy = t[keep], y[keep], dy[keep]
        if len(t) >= _MIN_POINTS:
            yield _Window(n, t, y, dy, baseline.log_likelihood(t, y, dy))


def _noise_scale(chi2, dof):
    """Window covariance scale chi2 / dof, floored at the expected low tail.

    A quieter window can legitimately tighten the errors, but in a short window a
    small chi2 is often chance. The scale is not allowed below the
    ``_SCALE_FLOOR_QUANTILE`` quantile of chi2 / dof under the GP model itself.
    """
    return max(chi2 / dof, stats.chi2.ppf(_SCALE_FLOOR_QUANTILE, dof) / dof)


def _timing_variances(windows, cost, baseline, depth, width, shifts):
    # Schur complement of the diagonal timing block. This propagates the
    # shared shape uncertainty without constructing a dense epoch-by-epoch matrix.
    shape_info = np.zeros((2, 2))
    shape_variance = np.zeros((2, 2))
    blocks = []
    for w, shift in zip(windows, shifts):
        local = np.array([depth, width, shift])
        steps = np.diag([max(1, depth) * 1e-3, 1e-3, 1e-3])
        info = np.empty((3, 3))
        for i, a in enumerate(steps):
            for j, b in enumerate(steps[: i + 1]):
                second = (
                    cost(w, *(local + a + b))
                    - cost(w, *(local + a - b))
                    - cost(w, *(local - a + b))
                    + cost(w, *(local - a - b))
                )
                info[i, j] = info[j, i] = second / (4 * a[i] * b[j])
        if info[2, 2] <= 0:
            return None
        cross = info[:2, 2] / info[2, 2]
        shape_block = info[:2, :2] - np.outer(cross, info[2, :2])
        shape_info += shape_block
        # Estimate a local covariance scale from the generalized residual sum
        # of squares. Activity and flares can make individual windows noisier
        # or quieter than the full-light-curve hyperparameters imply.
        zero_ll = baseline.log_likelihood(w.time, np.ones_like(w.flux), w.error)
        chi2 = 2 * (zero_ll - w.null + cost(w, *local))
        local_scale = _noise_scale(chi2, len(w.time) - 2)  # free window mean and time
        shape_variance += local_scale * shape_block
        blocks.append((cross, local_scale / info[2, 2]))
    if np.min(np.linalg.eigvalsh(shape_info)) <= 0:
        return None
    inverse = np.linalg.inv(shape_info)
    shape_cov = inverse @ shape_variance @ inverse
    return [var + cross @ shape_cov @ cross for cross, var in blocks]


def _learn_baseline(time, flux, error, period, t0, duration, delta, exposure):
    """Prepared arrays, exposure and the rotation GP learned outside the timing windows.

    Returns ``(time, flux, error, exposure, baseline)``, or None (logged) when too
    few cadences are usable or lie outside the +-delta windows.
    """
    time, flux, error = _prepare(time, flux, error)
    if len(time) < _MIN_POINTS:
        logger.warning(f"GP timing: only {len(time)} usable cadences; no transits timed.")
        return None
    if exposure is None or not np.isfinite(exposure) or exposure <= 0:
        exposure = np.median(np.diff(time))
    epoch = np.rint((time - t0) / period).astype(int)
    phase = time - (t0 + epoch * period)
    outside = abs(phase) > delta + (duration + exposure) / 2
    if outside.sum() < _MIN_POINTS:
        logger.warning(
            f"GP timing: only {int(outside.sum())} cadences outside the +-{delta:.3f} d "
            "timing windows to learn the rotation covariance; no transits timed."
        )
        return None
    baseline, _ = RotationBaseline.fit(time, flux, error, use=outside, use_threads=1)
    return time, flux, error, exposure, baseline


def _fixed_epoch(w, cost, depth, duration, limit, cadence, threshold, baseline):
    """Find a covered likelihood minimum for a transit of known depth and duration."""
    grid = np.linspace(-limit, limit, max(5, int(np.ceil(24 * limit)) + 1))
    values = [
        cost(w, depth, 1, x) if _covered(w.time, x * duration, duration, cadence) else np.inf
        for x in grid
    ]
    i = int(np.argmin(values))
    if i == 0 or i == len(grid) - 1 or not np.isfinite(values[i]):
        return None

    def objective(x):
        return cost(w, depth, 1, x)

    fit = minimize_scalar(objective, bounds=(grid[i - 1], grid[i + 1]), method="bounded")
    shift = fit.x
    snr = np.sqrt(max(0.0, -2 * fit.fun))
    if (
        not fit.success
        or abs(shift) >= _EDGE_FRACTION * limit
        or snr < threshold
        or not _covered(w.time, shift * duration, duration, cadence)
    ):
        return None
    h = 1e-3
    info = (objective(shift + h) + objective(shift - h) - 2 * fit.fun) / h**2
    if info <= 0:
        return None
    zero = baseline.log_likelihood(w.time, np.ones_like(w.flux), w.error)
    scale = _noise_scale(2 * (zero - w.null + fit.fun), len(w.time) - 2)
    err = duration * np.sqrt(scale / info)
    if _usable_tc_err(err, limit * duration):
        return shift * duration, err, snr
    return None


def _control_scores(t, f, e, period, t0, duration, depth, delta, exposure, baseline):
    """Test ingress/egress asymmetry at covered off-phase epochs, including empty ones.

    The derivative of the exposure-integrated template converts a flux asymmetry
    to a timing offset. Around the no-dip model the GP likelihood is exactly
    quadratic in this coefficient. These are control scores, not transit times.
    """
    if len(t) < _MIN_POINTS:
        return ()
    cadence = np.median(np.diff(t))
    centers = [(n, t0 + n * period) for n in np.unique(np.rint((t - t0) / period).astype(int))]
    half = _window_half(delta, duration, period)
    times = []
    for w in _windows(t, f, e, centers, half, baseline):
        if not _covered(w.time, 0, duration, cadence):
            continue
        h = 0.001 * duration
        template = (
            depth
            * (
                integrated_trapezoid(w.time, h, duration, exposure)
                - integrated_trapezoid(w.time, -h, duration, exposure)
            )
            / 0.002
        )
        # A timing contrast needs coverage at both ingress and egress.
        if not (np.any(template > depth * 1e-6) and np.any(template < -depth * 1e-6)):
            continue
        plus = baseline.log_likelihood(w.time, w.flux + template, w.error)
        minus = baseline.log_likelihood(w.time, w.flux - template, w.error)
        info = 2 * w.null - plus - minus
        if not np.isfinite(info) or info <= 0:
            continue
        shift = (plus - minus) / (2 * info)
        zero = baseline.log_likelihood(w.time, np.ones_like(w.flux), w.error)
        scale = _noise_scale(2 * (zero - w.null) - info * shift**2, len(w.time) - 2)
        times.append(
            TransitTime(
                w.epoch,
                t0 + w.epoch * period + duration * shift,
                duration * np.sqrt(scale / info),
                duration,
                depth,
                np.nan,
            )
        )
    return times


def _time_epochs(
    time, flux, error, period, t0, duration, delta, exposure, baseline, fixed_depth=None
):
    """Shared-shape timing of every covered epoch with a fixed rotation covariance.

    Returns a tuple of accepted ``TransitTime``, or None when no epoch reaches
    the seed S/N or the shared-shape fit fails.
    """
    cadence = np.median(np.diff(time))
    depth_scale = np.median(error)
    limit = delta / duration
    threshold = snr_threshold(delta, duration)

    def cost(w, depth, width, shift):
        model = integrated_trapezoid(w.time, shift * duration, width * duration, exposure)
        ll = baseline.log_likelihood(w.time, w.flux + depth * depth_scale * model, w.error)
        return w.null - ll

    def measure(windows, solution):
        """A TransitTime per window, or None where an acceptance cut fails."""
        dur = duration * solution.width
        out = []
        for w, shift, variance in zip(windows, solution.shifts, solution.variances):
            tc = t0 + w.epoch * period + shift * duration
            tc_err = duration * np.sqrt(variance)
            snr = np.sqrt(max(0, -2 * cost(w, solution.depth, solution.width, shift)))
            accepted = (
                abs(shift) < _EDGE_FRACTION * limit
                and snr >= threshold
                and _usable_tc_err(tc_err, delta)
                and _covered(w.time, shift * duration, dur, cadence)
            )
            depth = solution.depth * depth_scale
            out.append(TransitTime(int(w.epoch), tc, tc_err, dur, depth, snr) if accepted else None)
        return out

    epoch = np.rint((time - t0) / period).astype(int)
    centers = [(n, t0 + n * period) for n in np.unique(epoch)]
    half = _window_half(delta, duration, period)
    if fixed_depth is not None:
        times = []
        if not (np.isfinite(fixed_depth) and fixed_depth > 0):
            return ()
        for w in _windows(time, flux, error, centers, half, baseline):
            fit = _fixed_epoch(
                w, cost, fixed_depth / depth_scale, duration, limit, cadence, threshold, baseline
            )
            if fit is not None:
                shift, err, snr = fit
                times.append(
                    TransitTime(
                        w.epoch, t0 + w.epoch * period + shift, err, duration, fixed_depth, snr
                    )
                )
        return tuple(times)
    windows, guesses = [], []
    for w in _windows(time, flux, error, centers, half, baseline):
        best = _seed(w, cost, limit, duration, cadence, threshold)
        if best is not None:
            windows.append(w)
            guesses.append(best)
    if not windows:
        logger.debug(f"GP timing: no epoch reached the seed SNR of {threshold:.2f}.")
        return None

    _, depths, shifts = np.array(guesses).T
    depth_scale *= np.median(depths)  # keep both shape parameters near unity
    solution, reason = _solve(windows, cost, baseline, np.r_[1.0, 1.0, shifts], limit)
    if solution is None:
        logger.warning(f"GP timing: {reason}; no transits timed.")
        return None
    measured = measure(windows, solution)
    keep = np.array([m is not None for m in measured])
    if 0 < keep.sum() < len(windows):
        # Epochs that fail the cuts should not shape the shared depth and duration.
        kept = [w for w, k in zip(windows, keep) if k]
        start = np.r_[solution.depth, solution.width, solution.shifts[keep]]
        refit, reason = _solve(kept, cost, baseline, start, limit)
        if refit is None:
            logger.warning(
                f"GP timing: refit without the {len(windows) - len(kept)} rejected epochs "
                f"failed ({reason}); reporting the fit over all epochs."
            )
        else:
            measured = measure(kept, refit)
    return tuple(m for m in measured if m is not None)


def fit_gp_times(time, flux, error, period, t0, duration, delta, exposure, fixed_depth=None):
    """Fit one depth and duration and a time per epoch; return times and plotting flux.

    Timing uncertainties are the marginal Laplace errors of the joint shape/time
    fit, conditional on the rotation hyperparameters learned outside possible transits.
    The plotting flux is ``(time, detrended flux)``, or None when no GP trend
    was fitted; failures that leave no timings are logged as warnings.
    """
    learned = _learn_baseline(time, flux, error, period, t0, duration, delta, exposure)
    if learned is None:
        return (), None
    time, flux, error, exposure, baseline = learned
    times = _time_epochs(
        time, flux, error, period, t0, duration, delta, exposure, baseline, fixed_depth
    )
    if times is None:
        return (), None
    epoch = np.rint((time - t0) / period).astype(int)
    signal = np.zeros_like(flux)
    for m in times:
        sel = epoch == m.epoch
        signal[sel] = m.depth * integrated_trapezoid(time[sel], m.tc, m.duration, exposure)
    trend = baseline.trend(time, flux + signal, error, threads=1)
    return times, (time, flux - trend + 1)


def make_gp_timer(
    time, flux, error, period, t0, duration, delta, exposure, fixed_depth=None, control_shape=None
):
    """A reusable gp-joint ``Timer`` for ``ttv_null``, with the rotation GP learned once.

    The rotation covariance is learned outside the real ephemeris's timing
    windows, as in ``fit_gp_times``, and then held fixed while the timer is
    called at shifted epochs or on injected flux. Returns ``(timer, (time,
    flux, error))`` with the prepared arrays to pass to it, or None when
    ``fit_gp_times`` would time nothing for lack of cadences. With
    ``control_shape=(duration, depth)``, also return the timing-score function
    as the third element, sharing the same covariance.
    """
    learned = _learn_baseline(time, flux, error, period, t0, duration, delta, exposure)
    if learned is None:
        return None
    time, flux, error, exposure, baseline = learned

    def timer(t, f, e, p, t0_new):
        if len(t) < _MIN_POINTS:
            return ()
        times = _time_epochs(t, f, e, p, t0_new, duration, delta, exposure, baseline, fixed_depth)
        return times or ()

    if control_shape is not None:

        def control(t, f, e, p, epoch):
            return _control_scores(t, f, e, p, epoch, *control_shape, delta, exposure, baseline)

        return timer, (time, flux, error), control
    return timer, (time, flux, error)
