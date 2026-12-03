"""Offline timing calibration on Kepler Q14/Q15 PDCSAP photometry from MAST."""

from itertools import product
from pathlib import Path

import numpy as np

from quicklook.ttv import trapezoid
from quicklook.ttv_gp import fit_gp_times, integrated_trapezoid


def test_integrated_trapezoid_matches_exposure_quadrature():
    t = np.linspace(-0.12, 0.12, 97)
    exposure = 0.02043
    samples = (np.arange(1000) + 0.5) / 1000 - 0.5
    expected = trapezoid(t[:, None] + exposure * samples, 0, 0.18).mean(axis=1)
    np.testing.assert_allclose(integrated_trapezoid(t, 0, 0.18, exposure), expected, atol=1e-6)


def test_native_gp_timing_calibration():
    # MAST products kplr{KIC}-{2012277125453,2013011073258}_llc.fits
    # for Q14 and Q15 respectively. Select SAP_QUALITY == 0
    # and finite TIME, PDCSAP_FLUX and PDCSAP_FLUX_ERR. Divide flux and errors
    # by the median flux and use TIMEDEL (days) for long-cadence integration.
    pulls = []
    for kic, quarter in product(("006184894", "007303287"), (14, 15)):
        with np.load(Path(__file__).parent / "data" / f"kplr{kic}_q{quarter}.npz") as lc:
            t, y, err, exposure = (lc[k] for k in ("time", "flux", "error", "exposure"))
        for phase in range(3):
            period, t0, duration = 2.8, t.min() + 0.9 + 0.73 * phase, 0.18
            epochs = np.rint((t - t0) / period)
            centers = t0 + epochs * period + 0.26 * np.sin(epochs * 1.765 + phase)
            flux = y - 0.008 * integrated_trapezoid(t, centers, duration, exposure)
            times, (plot_time, _) = fit_gp_times(t, flux, err, period, t0, duration, 0.4, exposure)
            np.testing.assert_array_equal(plot_time, t)
            assert len(times) >= 28
            for event in times:
                truth = t0 + event.epoch * period + 0.26 * np.sin(event.epoch * 1.765 + phase)
                pulls.append((event.tc - truth) / event.tc_err)
    assert 0.8 <= np.std(pulls) <= 1.2
    assert 0.63 <= np.mean(np.abs(pulls) <= 1) <= 0.73
