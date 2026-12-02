"""Local measurements and figures for a fitted eclipsing binary."""

from collections import defaultdict
from io import BytesIO

import numpy as np
from scipy.optimize import least_squares

from .ttv import trapezoid


def _errors(result):
    """Formal one-sigma errors, inflated for excess local residual scatter."""
    if not result.success or np.any(result.active_mask):
        return None
    jac = result.jac
    if np.linalg.matrix_rank(jac) < jac.shape[1]:
        return None
    covariance = np.linalg.pinv(jac.T @ jac, hermitian=True)
    scale = max(1, 2 * result.cost / (len(result.fun) - len(result.x)))
    return np.sqrt(np.diag(covariance) * scale)


def measure_dip(time, flux, error, exposure, event):
    dt = time - event.t0
    width = event.duration
    keep = (abs(dt) < 2 * width) & np.isfinite(flux + error) & (error > 0)
    t, y, err = dt[keep], flux[keep], error[keep]
    if min(sum(t < -width / 2), sum(t > width / 2), sum(abs(t) < width / 2)) < 3:
        return None
    samples = t[:, None] + np.linspace(-3 / 7, 3 / 7, 7) * exposure

    def residual(theta):
        center, duration, depth, baseline, slope = theta
        profile = trapezoid(samples, center, duration).mean(axis=1)
        return (baseline + slope * t - depth * profile - y) / err

    result = least_squares(
        residual,
        [0, width, event.depth, np.median(y), 0],
        bounds=(
            [-width / 2, width / 2, 0, -np.inf, -np.inf],
            [width / 2, 2 * width, np.inf, np.inf, np.inf],
        ),
        x_scale="jac",
    )
    sigma = _errors(result)
    if sigma is None:
        return None
    center, duration, depth = result.x[:3]
    return dict(
        t0=event.t0 + center,
        duration=duration,
        depth=depth,
        t0_err=sigma[0],
        duration_err=sigma[1],
        depth_err=sigma[2],
    )


def _timing_residual(theta, dt, x, template, obs, sig):
    shifted = np.interp(dt - theta[0], x, template, left=1, right=1)
    return (shifted + theta[1] + theta[2] * dt - obs) / sig


def eclipse_diagnostics(frame, fit, events):
    """Time individual eclipses against the phase-folded, exposure-integrated model."""
    period, epoch = fit["period_days"], fit["epoch_bjd"]
    visits = []
    contacts = []
    phases = [("primary", 0), ("secondary", fit["secondary_phase"])]
    for source, group in frame.groupby("source"):
        t = group.time.to_numpy()
        model = group.binary_model.to_numpy()
        y = group.normalized_input.to_numpy()
        err = group.normalized_error.to_numpy()
        cadence = np.median(np.diff(t))
        if not np.isfinite(cadence) or cadence <= 0:
            continue
        for name, phase in phases:
            reference = epoch + phase * period
            cycles = np.rint((t - reference) / period).astype(int)
            offset = t - reference - cycles * period
            spacing = min(fit["secondary_phase"], 1 - fit["secondary_phase"]) * period
            keep = (abs(offset) < spacing / 2) & np.isfinite(model)
            order = np.argsort(offset[keep])
            x, template = offset[keep][order], model[keep][order]
            dark = template < 1 - 1e-7
            if dark.sum() < 3:
                continue
            lo, hi = x[dark][[0, -1]]
            width = hi - lo
            if width <= cadence or lo >= 0 or hi <= 0:
                continue
            for cycle in np.unique(cycles[keep & (model < 1 - 1e-7)]):
                center = reference + int(cycle) * period
                for edge, displacement in (("ingress", lo), ("egress", hi)):
                    contacts.append((int(source), name, edge, int(cycle), center + displacement))
                use = (cycles == cycle) & (offset > lo - width) & (offset < hi + width)
                use &= np.isfinite(y + err) & (err > 0)
                dt, obs, sig = offset[use], y[use], err[use]
                # Both wings and both out-of-eclipse baselines must be observed.
                if (
                    min(
                        sum(dt < lo),
                        sum(dt > hi),
                        sum((dt > lo) & (dt < 0)),
                        sum((dt > 0) & (dt < hi)),
                    )
                    < 2
                ):
                    continue

                result = least_squares(
                    _timing_residual,
                    [0, 0, 0],
                    args=(dt, x, template, obs, sig),
                    bounds=([-width / 3, -np.inf, -np.inf], [width / 3, np.inf, np.inf]),
                )
                sigma = _errors(result)
                if sigma is not None:
                    visits.append(
                        dict(
                            source=int(source),
                            eclipse=name,
                            cycle=int(cycle),
                            predicted_bjd=center,
                            oc_days=result.x[0],
                            timing_error_days=sigma[0],
                        )
                    )
    for event in events:
        matches = [
            c
            for c in contacts
            if c[0] == event["source"]
            and abs(c[-1] - event["t0"]) <= event["duration"] / 2 + event["exposure_days"] / 2
        ]
        event["contact"] = None
        if matches:
            _, name, edge, cycle, _ = min(matches, key=lambda c: abs(c[-1] - event["t0"]))
            event["contact"] = dict(eclipse=name, edge=edge, cycle=cycle)
    cycles_by_contact = defaultdict(set)
    for event in events:
        c = event["contact"]
        if c:
            cycles_by_contact[c["eclipse"], c["edge"]].add(c["cycle"])
    for event in events:
        c = event["contact"]
        event["recurrent_contact"] = bool(c and len(cycles_by_contact[c["eclipse"], c["edge"]]) > 1)
    return visits


def write_figures(archive, frame, fit, events):
    import matplotlib.pyplot as plt

    def save(fig, name):
        try:
            data = BytesIO()
            fig.savefig(data, format="png")
            archive.writestr(name, data.getvalue())
        finally:
            plt.close(fig)

    fig, axes = plt.subplots(3, 1, figsize=(8, 7), layout="constrained")
    phase = (frame.time - fit["epoch_bjd"]) / fit["period_days"]
    for ax, center, name in zip(axes, (0, fit["secondary_phase"]), ("Primary", "Secondary")):
        dx = (phase - center + 0.5) % 1 - 0.5
        span = min(0.15, fit["secondary_phase"] / 2, (1 - fit["secondary_phase"]) / 2)
        use = abs(dx) < span
        ax.plot(dx[use], frame.normalized_input[use], ".", ms=1, label="Observed")
        ax.plot(dx[use], frame.binary_model[use], ".", ms=1, label="Binary fit")
        ax.set(xlabel=f"Phase from {name.lower()} eclipse", ylabel="Relative flux")
        ax.legend()
    for name in ("primary", "secondary"):
        v = [r for r in fit["eclipse_timings"] if r["eclipse"] == name]
        if v:
            axes[2].errorbar(
                [r["predicted_bjd"] for r in v],
                [1440 * r["oc_days"] for r in v],
                yerr=[1440 * r["timing_error_days"] for r in v],
                fmt=".",
                label=name,
            )
    if fit["eclipse_timings"]:
        axes[2].legend()
    axes[2].axhline(0, lw=0.6, color="grey")
    axes[2].set(xlabel="Predicted eclipse (BJD TDB)", ylabel="O − C (minutes)")
    save(fig, "eclipses.png")
    for i, event in enumerate(events):
        dt = frame.time - event["t0"]
        use = (frame.source == event["source"]) & (abs(dt) <= 2 * event["duration"])
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=(7, 4), layout="constrained")
        raw = frame.raw_flux[use]
        axes[0].plot(dt[use] * 24, raw / raw.median(), ".", label="Raw aperture")
        for key, label in (("residual_flux", "Subtracted"), ("masked_flat_flux", "Masked")):
            axes[1].plot(dt[use] * 24, frame[key][use], ".", label=label)
        for ax in axes:
            ax.axvspan(-12 * event["duration"], 12 * event["duration"], color="grey", alpha=0.15)
            ax.set_ylabel("Relative flux")
            ax.legend()
        axes[1].set_xlabel(f"Hours from BJD {event['t0']:.5f}")
        save(fig, f"events/{i + 1:04d}.png")
