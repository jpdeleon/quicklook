import json
import subprocess
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from quicklook.circumbinary_io import read_curves


@pytest.fixture
def everest_file(tmp_path):
    t = np.arange(0, 28, 0.02)
    phase = (t - 1) / 4
    offset = (phase + 0.5) % 1 - 0.5
    secondary = (phase - 0.55 + 0.5) % 1 - 0.5
    flux = 1 - 0.25 * np.exp(-((offset / 0.015) ** 2)) - 0.1 * np.exp(-((secondary / 0.013) ** 2))
    flux[abs(t - 10.3) < 0.09] -= 0.009
    flux += np.random.default_rng(33).normal(0, 0.0004, len(t))
    quality = np.zeros(len(t), dtype=int)
    quality[0], quality[1] = 1 << 23, 1 << 26
    columns = [
        fits.Column(name=key, format="D", array=value)
        for key, value in dict(
            TIME=t, FCOR=flux, FRAW=flux * 1.05, FRAW_ERR=np.full(len(t), 0.0004)
        ).items()
    ]
    columns.append(fits.Column(name="QUALITY", format="J", array=quality))
    primary = fits.PrimaryHDU()
    primary.header.update(OBJECT="EPIC 123456789", CAMPAIGN=7, VERSION="2.0")
    lc = fits.BinTableHDU.from_columns(columns)
    lc.header.update(TIMEDEL=0.02, TIMESYS="TDB")
    path = tmp_path / "everest.fits"
    fits.HDUList([primary, lc]).writeto(path)
    return path


def test_everest_preserves_transit_flags_and_raw_flux(everest_file):
    frame, sources = read_curves([everest_file], "hard", "pdcsap")
    assert sources[0]["segment"] == 7
    assert sources[0]["flux"] == "FCOR"
    assert frame.time.iloc[0] == pytest.approx(2454833.02, abs=1e-8, rel=0)
    assert frame.quality.iloc[0] == 1 << 26
    np.testing.assert_allclose(frame.raw_flux, 1.05 * frame.flux)
    with pytest.raises(ValueError, match="Overlapping"):
        read_curves([everest_file, everest_file], "hard", "pdcsap")


def test_single_target_cli_writes_independent_reductions(everest_file, tmp_path):
    pytest.importorskip("pizzetti")
    catalog = tmp_path / "eb.csv"
    catalog.write_text("target,period_days,epoch_bjd\nEPIC123456789,4,2454834\n")
    args = [
        "run",
        "--name",
        "EPIC 123456789",
        "--circumbinary-search",
        "--lc-file",
        str(everest_file),
        "--eb-catalog",
        str(catalog),
        "--outdir",
        str(tmp_path),
        "--save",
    ]
    subprocess.run(
        [sys.executable, "-c", "from quicklook.cli.app import app; app()", *args], check=True
    )
    with ZipFile(tmp_path / "EPIC123456789_circumbinary.zip") as bundle:
        output = json.loads(bundle.read("search.json"))
        frame = pd.read_csv(bundle.open("lightcurve.csv"))
        assert bundle.read("eclipses.png").startswith(b"\x89PNG")
        assert bundle.read("events/0001.png").startswith(b"\x89PNG")
        assert "hypotheses" in output["orbit_search"]
        assert output["binary_fit"]["eclipse_timings"]
        assert bundle.read("lightcurve.png").startswith(b"\x89PNG")
    assert abs(output["binary_fit"]["period_days"] - 4) < 0.005
    assert any(abs(event["t0"] - 2454843.3) < 0.1 for event in output["events"])
    assert frame.loc[frame.eclipse_mask, "masked_flat_flux"].isna().all()
    assert frame.loc[~frame.eclipse_mask, "masked_flat_flux"].notna().any()


def test_joint_fit_recovers_shallow_eclipses_from_grazing_seed():
    pytest.importorskip("pizzetti")
    from quicklook.circumbinary import fit_binary, phase_distance

    epoch = 2458000.0
    time = epoch + np.arange(0, 24, 0.02)
    phase = (time - epoch) / 4
    flux = 1 - 0.004 * np.exp(-((phase_distance(phase, 0) / 0.009) ** 2))
    flux -= 0.003 * np.exp(-((phase_distance(phase, 0.49) / 0.009) ** 2))
    error = np.full(len(time), 0.00015)
    flux += np.random.default_rng(91).normal(0, error)
    model, fit = fit_binary(
        time,
        flux,
        error,
        np.full(len(time), 0.02),
        {
            "epoch_bjd": epoch,
            "period_days": 4,
            "secondary_phase": 0.49,
            "inclination_deg": 75,
            "radius_ratio": 0.95,
        },
    )
    assert abs(fit["period_days"] - 4) < 0.01
    for center in [0, 0.49]:
        assert model[abs(phase_distance(phase, center)) < 0.012].min() < 0.998


def test_chunk_detections_pair_once_and_reject_mask_crossing(monkeypatch):
    from types import SimpleNamespace

    from quicklook import circumbinary

    time = np.arange(20.0)
    eclipse = time == 15
    residual = np.ones_like(time)
    independent = np.where(eclipse, np.nan, residual)

    def event(t0):
        return SimpleNamespace(t0=t0, duration=2.0)

    def search(t, flux):
        np.testing.assert_array_equal(t, time)
        centers = [3, 15] if flux is residual else [2.4, 3.1, 9, 15.5]
        return SimpleNamespace(events=[event(t0) for t0 in centers])

    monkeypatch.setattr(circumbinary, "single_event_search", search)
    candidates = list(circumbinary.chunk_detections(time, residual, independent, eclipse))
    assert [(e.t0, primary, m.t0 if m else None) for e, primary, m in candidates] == [
        (3, "residual", 3.1),
        (15, "residual", None),
        (2.4, "masked", 2.4),
        (9, "masked", 9),
    ]


def test_dip_local_fit_has_uncertainties_and_rejects_partial_coverage():
    from types import SimpleNamespace
    from quicklook.circumbinary_diagnostics import measure_dip
    from quicklook.ttv import trapezoid

    t = np.arange(-0.5, 0.5, 0.003)
    err = np.full(t.size, 0.0004)
    y = 1 - 0.01 * trapezoid(t, 0.012, 0.20) + np.random.default_rng(12).normal(0, err)
    event = SimpleNamespace(t0=0, duration=0.19, depth=0.009)
    fit = measure_dip(t, y, err, 0.003, event)
    for key, truth in (("t0", 0.012), ("duration", 0.20), ("depth", 0.01)):
        assert 0 < fit[key + "_err"]
        assert abs(fit[key] - truth) < 4 * fit[key + "_err"]
    assert measure_dip(t[t < 0], y[t < 0], err[t < 0], 0.003, event) is None


def test_measured_eclipse_shift_and_repeated_contact():
    from quicklook.circumbinary_diagnostics import eclipse_diagnostics

    t = np.arange(-0.6, 3.6, 0.005)
    p = 2.0
    phase = (t + 1.0) % p - 1.0

    def curve(x):
        return 1 - 0.15 * np.maximum(1 - abs(x) / 0.12, 0)

    model = curve(phase)
    shift = 0.018 * (abs(t - 2.0) < 0.5)
    f = pd.DataFrame(
        dict(
            time=t,
            source=0,
            normalized_input=curve(phase - shift),
            normalized_error=0.001,
            binary_model=model,
        )
    )
    events = [dict(t0=c - 0.12, duration=0.04, exposure_days=0.005, source=0) for c in (0, 2)]
    timings = eclipse_diagnostics(f, dict(period_days=p, epoch_bjd=0, secondary_phase=0.5), events)
    assert [r["oc_days"] for r in timings] == pytest.approx([0, 0.018], abs=0.001)
    assert all(e["recurrent_contact"] for e in events)
