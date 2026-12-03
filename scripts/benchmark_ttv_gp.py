"""Compare native GP, Wotan GP + timing, and local cubic timing on the same dips.

Run from the repository root with OPENBLAS_NUM_THREADS=1 python -m scripts.benchmark_ttv_gp.
Use the first 20 days of each Q15 fixture to bound the dense Wotan GP fit.
"""

from pathlib import Path

import numpy as np
from wotan import flatten

from quicklook.ttv import fit_transit_times
from quicklook.ttv_gp import fit_gp_times, integrated_trapezoid
from quicklook.ttv_local import _robust_sigma, measure_offset


def compare(path, trial):
    with np.load(path) as lc:
        keep = lc["time"] < lc["time"][0] + 20
        time, flux, error = (lc[key][keep] for key in ("time", "flux", "error"))
        exposure = float(lc["exposure"])
    period, duration = 2.8, 0.18
    t0 = time[0] + 0.9 + 0.73 * trial

    def truth(epoch):
        return t0 + epoch * period + 0.26 * np.sin(epoch * 1.765 + trial)

    epochs = np.rint((time - t0) / period)
    flux = flux - 0.008 * integrated_trapezoid(time, truth(epochs), duration, exposure)
    times, _ = fit_gp_times(time, flux, error, period, t0, duration, 0.4, exposure)
    flat = flatten(
        time,
        flux,
        method="gp",
        kernel="periodic_auto",
        kernel_size=5,
        robust=True,
        break_tolerance=1,
    )
    classical = {v.epoch: v for v in fit_transit_times(time, flat, period, t0, duration, 0.4)}
    for event in times:
        if event.epoch not in classical:
            continue
        center = t0 + period * event.epoch
        cubic = measure_offset(time, flux, [center], duration, _robust_sigma(flux))
        if cubic is not None and cubic.usable:
            tc = np.array([event.tc, classical[event.epoch].tc, center + cubic.offset])
            yield 1440 * (tc - truth(event.epoch))


if __name__ == "__main__":
    errors = []
    for fixture in sorted(Path("tests/data").glob("kplr*_q15.npz")):
        for trial in range(3):
            errors.extend(compare(fixture, trial))
    print(f"{len(errors)} epochs accepted by all three methods")
    print("Median absolute timing error (minutes), joint GP / Wotan GP / cubic:")
    print(np.median(np.abs(errors), axis=0))
