"""Binning of folded light curves in the phase-folded panels."""

import matplotlib

matplotlib.use("Agg")

import astropy.units as u
import lightkurve as lk
import matplotlib.pyplot as plt
import numpy as np
import pytest
from astropy.table import Column, MaskedColumn

from quicklook.plot import _plot_binned_phase_lc, _strip_for_bin

PERIOD = 3.0


def _big_endian_lc():
    """A folded LC with the big-endian extra columns that QLP FITS files carry."""
    t = np.linspace(3000.0, 3027.0, 5000)
    lc = lk.LightCurve(
        time=t,
        flux=np.ones(len(t), dtype=">f4"),
        flux_err=np.full(len(t), 1e-3, dtype=">f4"),
    )
    lc["sap_flux"] = np.ones_like(t).astype(">f4") * u.electron / u.s
    # QLP masks det_flux_err in runs; a phase bin whose values are all masked
    # made nanmean return the read-only np.ma.masked constant and then divide
    # into it in place ("output array is read-only").
    mask = np.zeros(len(t), bool)
    phase = (t - 3001.0 + PERIOD / 2) % PERIOD - PERIOD / 2
    mask[(phase > 0.1) & (phase < 0.2)] = True
    lc["det_flux"] = MaskedColumn(np.ones(len(t), dtype=">f4"), mask=mask)
    lc["sap_bkg"] = Column(np.ones(len(t), dtype=">f4"))
    lc["quality"] = np.zeros(len(t), dtype=">i4")
    lc["sector"] = np.array(["s98"] * len(t))
    folded = lc.fold(period=PERIOD, epoch_time=3001.0)
    return folded[np.abs(folded.time.value) < 0.3]


def test_strip_for_bin_converts_numeric_columns_to_native_byte_order():
    stripped = _strip_for_bin(_big_endian_lc().copy())

    assert "sector" not in stripped.colnames
    assert stripped["sap_flux"].dtype.isnative
    assert stripped["quality"].dtype.isnative
    assert stripped["det_flux"].dtype.isnative
    assert stripped["sap_bkg"].dtype.isnative
    assert stripped["flux"].dtype.isnative
    assert stripped["sap_flux"].unit == u.electron / u.s


def test_binning_big_endian_columns_does_not_fail_on_read_only_output():
    fig, ax = plt.subplots()
    try:
        _plot_binned_phase_lc(_big_endian_lc(), lambda t: t / PERIOD, 10, ax)
        assert len(ax.lines) > 0
    finally:
        plt.close(fig)


def test_binning_masked_complex_column_preserves_imaginary_values():
    lc = lk.LightCurve(
        time=3000.0 + np.array([0.0, 1.0, 3.2, 4.2]) / 1440,
        flux=np.ones(4),
    ).fold(period=PERIOD, epoch_time=3000.0)
    lc["complex_extra"] = MaskedColumn(
        np.array([1 + 2j, 3 + 4j, 5 + 6j, 7 + 8j], dtype=">c8"),
        mask=[False, True, False, False],
    )

    stripped = _strip_for_bin(lc)
    assert stripped["complex_extra"].dtype == np.dtype(np.complex64)
    assert np.isnan(stripped["complex_extra"][1])
    binned = stripped.bin(time_bin_size=3 * u.minute)
    np.testing.assert_allclose(binned["complex_extra"], [1 + 2j, 6 + 7j])


@pytest.mark.parametrize("col", ["time", "flux", "flux_err"])
def test_strip_for_bin_keeps_core_columns(col):
    assert col in _strip_for_bin(_big_endian_lc().copy()).colnames
