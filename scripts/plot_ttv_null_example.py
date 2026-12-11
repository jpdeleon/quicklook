"""Generate the #105 example from the Kepler Q15 fixture (run as a module)."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from quicklook.ttv_gp import fit_gp_times, integrated_trapezoid, make_gp_timer
from quicklook.ttv_null import empirical_null, null_statistic
from quicklook.ttv import TTV_PVALUE_MAX, ttv_statistics


def main():
    with np.load("tests/data/kplr006184894_q15.npz") as data:
        t, f, e, exposure = (data[k] for k in ("time", "flux", "error", "exposure"))
    period, duration, depth = 2.8, 0.18, 0.008
    t0 = t.min() + 0.9
    epochs = np.rint((t - t0) / period)
    center = t0 + epochs * period + 0.012 * np.sin(1.765 * epochs)
    flux = f - depth * integrated_trapezoid(t, center, duration, exposure)
    times, _ = fit_gp_times(t, flux, e, period, t0, duration, duration, exposure)
    stats = ttv_statistics(times)
    shape = (np.median([tt.duration for tt in times]), np.median([tt.depth for tt in times]))
    timer, arrays, control = make_gp_timer(
        t, flux, e, period, t0, duration, duration, exposure, control_shape=shape
    )
    null = empirical_null(
        *arrays,
        period,
        t0,
        *shape,
        duration,
        null_statistic(times),
        timer,
        n_injections=20,
        rng=np.random.default_rng(105),
        control_timer=control,
    )
    fig, (oc, ax) = plt.subplots(2, 1, figsize=(8, 5.6), layout="constrained")
    fig.suptitle("Injected timing variations in Kepler Q15 photometry · KIC 6184894")
    oc.axhline(0, color="0.75", lw=1)
    oc.errorbar(
        stats.epochs,
        stats.oc * 1440,
        yerr=stats.oc_err * 1440,
        fmt="o",
        markersize=4,
        color="#205875",
        capsize=2,
    )
    oc.set(xlabel="Transit epoch", ylabel="O−C (minutes)")
    ax.scatter(
        range(1, 1 + len(null.control_phases)),
        -np.log10(null.control_statistics),
        marker="D",
        color="#b45520",
        label="Off-phase control",
    )
    ax.scatter(
        np.arange(1, 1 + len(null.injection_statistics)),
        -np.log10(null.injection_statistics),
        marker="o",
        facecolors="none",
        edgecolors="#205875",
        label="Constant-period injection",
    )
    ax.axhline(
        -np.log10(TTV_PVALUE_MAX), ls="--", color="0.45", label="Analytic detection threshold"
    )
    observed = f"= {null.statistic:.2g}" if null.statistic > 0 else "< 1e−300"
    ax.set_yscale("symlog", linthresh=3)
    ax.set_ylim(-0.15, 75)
    ax.set_yticks([0, 1, 2, 3, 10, 50], labels=["0", "1", "2", "3", "10", "50"])
    ax.set_xticks([1, 2, 3, 5, 10, 15, 20])
    ax.set(
        xlabel="Trial within each series",
        ylabel="−log₁₀(p-value)",
        title=f"Observed p {observed}    ·    {null.n_controls}/3 controls    ·    empirical FAP = {null.fap:.3f}",
    )
    ax.legend(fontsize=8, loc="upper right")
    fig.savefig(Path("docs/img/ttv-gp-null-example.png"), dpi=160)
    plt.close(fig)
    print(null)


if __name__ == "__main__":
    main()
