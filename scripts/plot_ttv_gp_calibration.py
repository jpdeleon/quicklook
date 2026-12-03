"""Plot joint-GP timing recovery and uncertainty calibration on the Kepler fixtures.

Injects the same transit trains as tests/test_ttv_gp.py into quality-filtered
Kepler Q14/Q15 PDCSAP photometry, times them with fit_gp_times and writes

- docs/img/ttv-gp-injection-recovery.png: aligned transits and O-C for one train
- docs/img/ttv-gp-calibration.png: timing pulls and 68% interval coverage

Run from the repository root:
OPENBLAS_NUM_THREADS=1 python -m scripts.plot_ttv_gp_calibration
"""

from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from quicklook.ttv_gp import fit_gp_times, integrated_trapezoid  # noqa: E402

DATA = Path("tests/data")
OUT = Path("docs/img")
STARS = ("006184894", "007303287")
QUARTERS = (14, 15)
PERIOD, DURATION, DEPTH, DELTA = 2.8, 0.18, 0.008, 0.4
TTV_AMPLITUDE, TTV_FREQUENCY = 0.26, 1.765
COVERAGE_TARGET = (63.0, 73.0)  # percent, proposed in issue #89
SHOWCASE = ("006184894", 15, 0)  # star, quarter, train shown in the recovery figure
TEAL, NAVY, RED = "#0f7b7b", "#2f4b6e", "#d62728"


def _truth(t0, epoch, phase):
    return t0 + epoch * PERIOD + TTV_AMPLITUDE * np.sin(epoch * TTV_FREQUENCY + phase)


def run_train(kic, quarter, phase):
    """Inject one transit train and time it; returns times, plot curve and t0."""
    with np.load(DATA / f"kplr{kic}_q{quarter}.npz") as lc:
        t, y, err, exposure = (lc[k] for k in ("time", "flux", "error", "exposure"))
    t0 = t.min() + 0.9 + 0.73 * phase
    epochs = np.rint((t - t0) / PERIOD)
    flux = y - DEPTH * integrated_trapezoid(t, _truth(t0, epochs, phase), DURATION, exposure)
    times, curve = fit_gp_times(t, flux, err, PERIOD, t0, DURATION, DELTA, exposure)
    return times, curve, t0


def _linear_ephemeris(epochs, tc, err):
    coef = np.polyfit(epochs, tc, 1, w=1 / err)
    return lambda n: np.polyval(coef, n)


def plot_recovery(times, curve, t0, phase, kic, quarter, path):
    epochs = np.array([m.epoch for m in times])
    tc = np.array([m.tc for m in times])
    err = np.array([m.tc_err for m in times])
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8.4, 7.0), constrained_layout=True)

    time, flux = curve
    by_epoch = {m.epoch: m.tc for m in times}
    nearest = np.rint((time - t0) / PERIOD).astype(int)
    hours = np.array([24 * (x - by_epoch.get(n, np.nan)) for x, n in zip(time, nearest)])
    near = np.abs(hours) < 6.5
    points = top.scatter(
        hours[near], flux[near], c=nearest[near], s=2, cmap="viridis", vmin=0, alpha=0.8
    )
    edges = np.linspace(-6.5, 6.5, 41)
    centers = (edges[1:] + edges[:-1]) / 2
    which = np.digitize(hours[near], edges) - 1
    binned = [np.median(flux[near][which == i]) for i in range(len(centers))]
    top.plot(centers, binned, "o-", color="red", ms=4, label="binned")
    top.set(xlabel="Hours from fitted mid-transit", ylabel="Normalized Flux")
    top.set_title(f"{len(times)} transits aligned on fitted times")
    top.legend(loc="lower left")
    fig.colorbar(points, ax=top, label="Epoch")

    model = _linear_ephemeris(epochs, tc, err)
    injected = _truth(t0, epochs, phase)
    bottom.axhline(0, color="gray", ls="--", lw=1)
    bottom.plot(
        epochs,
        1440 * (injected - model(epochs)),
        "o",
        mfc="none",
        mec=TEAL,
        ms=9,
        mew=1.5,
        label="Injected mid-time",
    )
    bottom.errorbar(
        epochs,
        1440 * (tc - model(epochs)),
        1440 * err,
        fmt="o",
        color=RED,
        ms=4,
        label="GP fit (±1σ)",
    )
    bottom.set(xlabel="Epoch", ylabel="O−C [min]")
    bottom.set_title("Timing relative to the fitted linear ephemeris")
    bottom.legend(loc="lower right", bbox_to_anchor=(1, 1.08), ncol=2, fontsize=9)
    for ax in (top, bottom):
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"KIC {int(kic)} · Kepler Q{quarter} · injected TTV recovery", weight="bold")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_calibration(pulls, path):
    pooled = np.concatenate(list(pulls.values()))
    fig, (hist, cover) = plt.subplots(1, 2, figsize=(9.5, 4.1), constrained_layout=True)

    hist.hist(
        pooled,
        bins=np.arange(-6, 6.01, 0.5),
        density=True,
        color=TEAL,
        alpha=0.65,
        edgecolor="white",
    )
    grid = np.linspace(-6, 6, 400)
    hist.plot(grid, stats.norm.pdf(grid), color="#253041", lw=1.8, label="Standard normal")
    hist.set(xlabel="(Fitted − injected mid-time) / reported σ", ylabel="Probability density")
    hist.set_title(f"{len(pooled)} recovered mid-times (σ of pulls = {np.std(pooled):.2f})")
    hist.legend(frameon=False)

    groups = [(f"Q{q}", np.asarray(pulls[q])) for q in sorted(pulls)] + [("Pooled", pooled)]
    cover.axhspan(*COVERAGE_TARGET, color="#dde9d8", label="Issue #89 target (63–73%)")
    cover.axhline(68.27, color="#46624d", ls="--", lw=1)
    for x, (name, p) in enumerate(groups):
        pct = 100 * np.mean(np.abs(p) <= 1)
        cover.plot(x, pct, "o", ms=9, color=TEAL if name == "Pooled" else NAVY)
        cover.annotate(
            f"{pct:.1f}%", (x, pct), xytext=(0, 9), textcoords="offset points", ha="center"
        )
    cover.set_xticks(range(len(groups)), [f"{n}\n(n={len(p)})" for n, p in groups])
    cover.set(xlim=(-0.5, len(groups) - 0.5), ylim=(60, 79), ylabel="Injected times within ±1σ (%)")
    cover.set_title("Empirical interval coverage")
    cover.legend(loc="lower center", frameon=False, fontsize=9)
    for ax in (hist, cover):
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Joint-GP timing uncertainties on Kepler injections", weight="bold")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pulls = {q: [] for q in QUARTERS}
    for kic, quarter, phase in product(STARS, QUARTERS, range(3)):
        times, curve, t0 = run_train(kic, quarter, phase)
        for m in times:
            pulls[quarter].append((m.tc - _truth(t0, m.epoch, phase)) / m.tc_err)
        if (kic, quarter, phase) == SHOWCASE:
            plot_recovery(
                times, curve, t0, phase, kic, quarter, OUT / "ttv-gp-injection-recovery.png"
            )
    plot_calibration(pulls, OUT / "ttv-gp-calibration.png")
    for quarter, p in pulls.items():
        p = np.asarray(p)
        print(
            f"Q{quarter}: n={len(p)} std={np.std(p):.3f} "
            f"coverage={100 * np.mean(np.abs(p) <= 1):.1f}%"
        )
    pooled = np.concatenate(list(pulls.values()))
    print(
        f"Pooled: n={len(pooled)} std={np.std(pooled):.3f} "
        f"coverage={100 * np.mean(np.abs(pooled) <= 1):.1f}% "
        f"({int(np.sum(np.abs(pooled) <= 1))}/{len(pooled)})"
    )


if __name__ == "__main__":
    main()
