import os
import numpy as np
import pytest
import requests
from types import SimpleNamespace
import lightkurve as lk
from astroquery.exceptions import RemoteServiceError

from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from quicklook import tglc
from quicklook.tglc import find_target_index, fit_lc, get_tglc_lc

_NETWORK_ERRORS = (
    RemoteServiceError,
    requests.exceptions.HTTPError,
    requests.exceptions.ConnectionError,
    ConnectionError,
    TimeoutError,
)


@pytest.fixture
def tglc_inputs():
    """Bright, isolated, single-target config for a TGLC smoke run.

    pi Men (TIC 261136679) has FFI coverage in sector 1. Size 50 is the
    minimum allowed cutout (enforced by get_tglc_lc).
    """
    return {
        "target_name": "TIC 261136679",
        "sector": 1,
        "size": 50,
        "limit_mag": 13,
        "verbose": False,
    }


@pytest.mark.network
def test_get_tglc_lc(tglc_inputs):
    """End-to-end TGLC ePSF pipeline smoke test."""
    try:
        lc = get_tglc_lc(**tglc_inputs)
    except _NETWORK_ERRORS as e:
        if os.getenv("CI", "false") == "true":
            pytest.xfail(f"Network failure (not a bug): {e}")
        raise

    assert isinstance(lc, lk.LightCurve)
    assert len(lc) > 0
    assert np.isfinite(np.nanmedian(lc.flux.value))
    assert lc.sector == tglc_inputs["sector"]


@pytest.mark.parametrize("bad_size", [0, 1, 25, 49, 100, 150, 200])
def test_get_tglc_lc_rejects_out_of_range_size(bad_size, tglc_inputs):
    """Sizes outside [50, 99] must raise ValueError before any network call."""
    inputs = {**tglc_inputs, "size": bad_size}
    with pytest.raises(ValueError, match="cutsize must be between 50 and 99"):
        get_tglc_lc(**inputs)


@pytest.mark.parametrize("good_size", [50, 75, 99])
def test_get_tglc_lc_accepts_in_range_size(good_size, tglc_inputs, monkeypatch):
    """Sizes 50-99 must pass validation. Stub the pipeline so this is offline."""
    inputs = {**tglc_inputs, "size": good_size}
    sentinel = RuntimeError("stub-pipeline-reached")

    def _boom(*args, **kwargs):
        raise sentinel

    # First thing get_tglc_lc does after validation is build a Source_cut.
    # If validation passes, we should hit this stub (not a ValueError).
    monkeypatch.setattr("quicklook.tglc.Source_cut", _boom)
    with pytest.raises(RuntimeError, match="stub-pipeline-reached"):
        get_tglc_lc(**inputs)


def test_fit_lc_prior_requires_coordinate_arrays():
    """When prior is set, fit_lc must be given x_all and y_all."""
    with pytest.raises(ValueError, match="requires x_all and y_all"):
        fit_lc(
            A=np.zeros((1, 1)),
            source=object(),
            star_info=None,
            x=0.0,
            y=0.0,
            star_num=0,
            e_psf=np.zeros((1, 1)),
            near_edge=False,
            prior=0.1,
        )


def test_get_tglc_lc_strips_hdulist_from_cached_source(tglc_inputs, tmp_path, monkeypatch):
    source = _cached_source(tglc_inputs)
    source.hdulist = ["stand-in-for-a-huge-raw-hdulist"]
    _write_cache(tmp_path, tglc_inputs, source)
    captured = {}

    def capture_and_stop(source):
        captured["source"] = source
        raise RuntimeError("stub-pipeline-reached")

    monkeypatch.setattr(tglc, "get_psf", capture_and_stop)
    with pytest.raises(RuntimeError, match="stub-pipeline-reached"):
        get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)

    assert captured["source"].hdulist is None


def test_fit_lc_prior_none_keeps_default_behavior():
    """prior=None (default) must not require x_all/y_all and must not raise
    the new ValueError. We trigger a different failure later (missing data)
    to confirm validation passed."""
    # Build a minimal source that has the attributes fit_lc touches before
    # the psf-fit block. We only need to reach past the prior-branch guard.
    with pytest.raises(Exception) as excinfo:
        fit_lc(
            A=np.zeros((1, 1)),
            source=object(),
            star_info=None,
            x=0.0,
            y=0.0,
            star_num=0,
            e_psf=np.zeros((1, 1)),
            near_edge=False,
        )
    # The failure must NOT be the prior-coord-array guard.
    assert "requires x_all and y_all" not in str(excinfo.value)


# --- target identification (regression for the gaia[0] bug) ------------------


def _fake_source(with_coords=True):
    """Stand-in Source_cut: gaia sorted by brightness, target is NOT row 0."""
    from types import SimpleNamespace

    gaia = Table(
        {
            "designation": ["bright-neighbour", "target", "faint"],
            "tess_mag": [8.5, 10.6, 14.0],
            "ra": [68.174, 68.416, 68.417],
            "dec": [-51.755, -51.957, -51.950],
            "sector_3_x": [10.0, 49.2, 50.5],
            "sector_3_y": [80.0, 48.9, 60.0],
        }
    )
    src = SimpleNamespace(gaia=gaia, size=99, sector=3)
    if with_coords:
        src.target_ra, src.target_dec = 68.4161, -51.9574
    return src


def test_find_target_index_matches_target_coordinates_not_brightest():
    assert find_target_index(_fake_source()) == 1


def test_find_target_index_falls_back_to_cutout_centre_for_legacy_cache():
    assert find_target_index(_fake_source(with_coords=False)) == 1


def test_find_target_index_empty_gaia_raises():
    src = _fake_source()
    src.gaia = src.gaia[:0]
    with pytest.raises(ValueError, match="No Gaia stars"):
        find_target_index(src)


@pytest.mark.parametrize("bad_prior", [0, -0.1, 0.0])
def test_get_tglc_lc_rejects_non_positive_prior(bad_prior, tglc_inputs):
    """prior must be a positive float or None; reject before any network call."""
    with pytest.raises(ValueError, match="prior must be a positive float or None"):
        get_tglc_lc(**tglc_inputs, prior=bad_prior)


@pytest.mark.parametrize("good_prior", [None, 0.1, 1.0])
def test_get_tglc_lc_accepts_valid_prior(good_prior, tglc_inputs, monkeypatch):
    """Valid priors pass validation and reach the pipeline (stubbed offline)."""

    def _boom(*args, **kwargs):
        raise RuntimeError("stub-pipeline-reached")

    monkeypatch.setattr("quicklook.tglc.Source_cut", _boom)
    with pytest.raises(RuntimeError, match="stub-pipeline-reached"):
        get_tglc_lc(**tglc_inputs, prior=good_prior, use_cache=False)


def _flagged_lc():
    """Light curve with get_tglc_lc-style TESS and TGLC flag columns."""
    lc = lk.TessLightCurve(time=np.arange(6.0), flux=np.ones(6))
    tess = np.array([0, 128, 2048, 0, 0, 16384], dtype=np.int32)  # manual, straylight, badcal
    lc["tess_flags"] = tess
    lc["quality"] = tess
    lc["tglc_flags"] = np.array([0, 0, 0, 1, 0, 0], dtype=np.int16)
    return lc


@pytest.mark.parametrize(
    "bitmask,expected",
    [
        ("none", [True] * 6),
        # default: manual exclude + bad calibration, not straylight; TGLC flag always
        ("default", [True, False, True, False, True, False]),
        ("hard", [True, False, False, False, True, False]),
        ("hardest", [True, False, False, False, True, False]),
        (128, [True, False, True, False, True, True]),
    ],
)
def test_tglc_quality_mask_combines_tess_bitmask_and_tglc_flag(bitmask, expected):
    from quicklook.tglc import tglc_quality_mask

    assert tglc_quality_mask(_flagged_lc(), bitmask).tolist() == expected


@pytest.mark.parametrize(
    "origin, expected",
    [
        # The PSF fit already excludes saturated pixels, so a saturated core does
        # not invalidate PSF photometry; it does invalidate the 3x3 aperture.
        ("cal_psf_flux", [True, True, False, True]),
        ("cal_aper_flux", [True, False, True, False]),
        (None, [True, False, False, False]),
    ],
)
def test_tglc_quality_mask_saturation_depends_on_flux_product(origin, expected):
    from quicklook.tglc import (
        APERTURE_INVALID,
        PROCESSING_VERSION,
        PSF_INVALID,
        SATURATED,
        tglc_quality_mask,
    )

    lc = lk.LightCurve(time=np.arange(4.0), flux=np.ones(4))
    lc["tess_flags"] = np.zeros(4, dtype=np.int32)
    lc["tglc_flags"] = np.array(
        [0, SATURATED | APERTURE_INVALID, PSF_INVALID, SATURATED], dtype=np.int32
    )
    lc.meta["PROCVER"] = PROCESSING_VERSION
    if origin is not None:
        lc.meta["FLUX_ORIGIN"] = origin
    assert tglc_quality_mask(lc).tolist() == expected


def test_saturated_neighbour_outside_aperture_is_not_flagged(tglc_inputs, monkeypatch):
    source = _cached_source(tglc_inputs)
    n = len(source.time)
    source.time = 1350 + np.arange(n) / 48
    source.gaia = Table(
        {
            "designation": ["Gaia DR3 123"],
            "tess_mag": [10.0],
            "tess_flux_ratio": [1.0],
            "phot_g_mean_mag": [10.0],
            "phot_bp_mean_mag": [10.1],
            "phot_rp_mean_mag": [9.9],
            "ra": [1.0],
            "dec": [2.0],
            "sector_1_x": [25.0],
            "sector_1_y": [25.0],
        }
    )
    source.tic = Table({"TIC": [261136679], "dr3_source_id": [123]})
    source.flux = np.full((n, source.size, source.size), 50.0)
    source.flux[:, 25, 25] += 1000 * (1 + 0.01 * np.arange(n))
    # Two pixels from the target with no dilation: outside the 3x3 aperture.
    source.flux[1, 25, 27] = 90000
    gy, gx = np.indices((23, 23)) - 11
    psf = 1000 * np.exp(-(gx**2 + gy**2) / 8)
    parameters = np.tile(np.r_[psf.ravel(), 0.0, 0.0, 50.0], (n, 1))
    monkeypatch.setattr(tglc, "Source_cut", lambda *args, **kwargs: source)
    monkeypatch.setattr(tglc, "_fit_epsf_series", lambda *args, **kwargs: parameters)

    lc = get_tglc_lc(
        **tglc_inputs, prior=None, use_cache=False, saturation_dilation=0, photometry="aperture"
    )
    assert not np.any(lc["tglc_flags"] & tglc.SATURATED)


def test_epsf_cache_prunes_stale_fits_for_same_target(tglc_inputs, tmp_path, stub_pipeline):
    source = _cached_source(tglc_inputs)
    _write_cache(tmp_path, tglc_inputs, source)
    epsf_dir = tmp_path / "epsf"
    epsf_dir.mkdir()
    legacy = epsf_dir / "epsf_TIC261136679_s1_size50.npy"
    np.save(legacy, np.zeros((4, 7)))
    other_target = epsf_dir / "epsf_TIC2611366790_s1_size50_0123456789abcdef.npz"
    other_target.write_bytes(b"")

    with pytest.raises(RuntimeError, match="stub-after-epsf"):
        get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)
    first = sorted(epsf_dir.glob("epsf_TIC261136679_s1_size50_*.npz"))
    assert len(first) == 1

    source.flux[0, 0, 0] += 1
    _write_cache(tmp_path, tglc_inputs, source)
    with pytest.raises(RuntimeError, match="stub-after-epsf"):
        get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)
    second = sorted(epsf_dir.glob("epsf_TIC261136679_s1_size50_*.npz"))
    assert len(second) == 1 and second != first
    assert not legacy.exists()
    assert other_target.exists()


@pytest.mark.parametrize(
    "sector, expected", [(1, 1800), (26, 1800), (27, 600), (55, 600), (56, 200)]
)
def test_ffi_exposure_by_sector(sector, expected):
    assert tglc._ffi_exposure(sector) == expected


def test_tglc_quality_mask_without_flag_columns_keeps_everything():
    from quicklook.tglc import tglc_quality_mask

    lc = lk.LightCurve(time=np.arange(3.0), flux=np.ones(3))
    assert tglc_quality_mask(lc, "hard").tolist() == [True, True, True]


def _write_cache(cache_dir, inputs, source):
    import pickle

    slug = inputs["target_name"].replace(" ", "")
    tag = f"s{inputs['sector']}_size{inputs['size']}"
    os.makedirs(cache_dir / "source", exist_ok=True)
    with (cache_dir / "source" / f"source_{slug}_{tag}.pkl").open("wb") as fh:
        pickle.dump(source, fh, pickle.HIGHEST_PROTOCOL)


def _cached_source(inputs):
    size = inputs["size"]
    return SimpleNamespace(
        hdulist=None,
        sector=inputs["sector"],
        camera=1,
        ccd=2,
        source_schema_version=tglc.SOURCE_SCHEMA_VERSION,
        requested_target=inputs["target_name"],
        limit_mag=inputs["limit_mag"],
        target_ra=1.0,
        target_dec=2.0,
        size=size,
        time=np.arange(4.0),
        quality=np.zeros(4, dtype=np.int32),
        cadence=np.arange(4),
        flux=np.ones((4, size, size)),
        mask=np.ma.zeros((size, size)),
    )


@pytest.fixture
def stub_pipeline(monkeypatch, tglc_inputs):
    calls = {"source_cut": 0, "epsf_fit": 0}

    def fake_source_cut(*args, **kwargs):
        calls["source_cut"] += 1
        return _cached_source(tglc_inputs)

    def fake_fit(*args, **kwargs):
        calls["epsf_fit"] += 1
        return np.zeros((4, 7))

    def stop_after_epsf(source):
        raise RuntimeError("stub-after-epsf")

    # over_size=2 and three background columns.
    monkeypatch.setattr(tglc, "Source_cut", fake_source_cut)
    monkeypatch.setattr(tglc, "get_psf", lambda source: (np.zeros((4, 7)), None, 2, None, None))
    monkeypatch.setattr(tglc, "_fit_epsf_series", fake_fit)
    monkeypatch.setattr(tglc, "find_target_index", stop_after_epsf)
    return calls


@pytest.mark.parametrize("missing_field", ["target_ra", "source_schema_version"])
def test_get_tglc_lc_rebuilds_legacy_source(tglc_inputs, tmp_path, stub_pipeline, missing_field):
    source = _cached_source(tglc_inputs)
    delattr(source, missing_field)
    _write_cache(tmp_path, tglc_inputs, source)
    with pytest.raises(RuntimeError, match="stub-after-epsf"):
        get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)
    assert stub_pipeline == {"source_cut": 1, "epsf_fit": 1}


def test_get_tglc_lc_refits_legacy_epsf_and_reuses_fingerprinted_cache(
    tglc_inputs,
    tmp_path,
    stub_pipeline,
):
    source = _cached_source(tglc_inputs)
    _write_cache(tmp_path, tglc_inputs, source)
    (tmp_path / "epsf").mkdir()
    np.save(tmp_path / "epsf" / "epsf_TIC261136679_s1_size50.npy", np.zeros((4, 7)))

    for _ in range(2):
        with pytest.raises(RuntimeError, match="stub-after-epsf"):
            get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)
    assert stub_pipeline == {"source_cut": 0, "epsf_fit": 1}

    source.flux[0, 0, 0] += 1
    _write_cache(tmp_path, tglc_inputs, source)
    with pytest.raises(RuntimeError, match="stub-after-epsf"):
        get_tglc_lc(**tglc_inputs, cache_dir=tmp_path)
    assert stub_pipeline == {"source_cut": 0, "epsf_fit": 2}


@pytest.mark.parametrize("x, prior", [(25.2, None), (25.2, 0.1), (0.2, 0.1)])
def test_local_tglc_flags_and_keeps_usable_aperture(tglc_inputs, monkeypatch, tmp_path, x, prior):
    source = _cached_source(tglc_inputs)
    source.time = 1350 + np.arange(24) / 48
    source.time[0] = np.nan
    source.cadence = 1000 + np.arange(24)
    source.quality = np.zeros(24, dtype=np.int32)
    source.gaia = Table(
        {
            "designation": ["Gaia DR3 123"],
            "tess_mag": [10.0],
            "tess_flux_ratio": [1.0],
            "phot_g_mean_mag": [10.0],
            "phot_bp_mean_mag": [10.1],
            "phot_rp_mean_mag": [9.9],
            "ra": [1.0],
            "dec": [2.0],
            "sector_1_x": [x],
            "sector_1_y": [25.3],
        }
    )
    source.tic = Table({"TIC": [261136679], "dr3_source_id": [123]})
    ypix, xpix = np.indices((source.size, source.size))
    kernel = 1000 * np.exp(-((xpix - x) ** 2 + (ypix - 25.3) ** 2) / 2)
    source.flux = np.broadcast_to(50 + kernel, (24, source.size, source.size)).copy()
    source.flux[0] = np.nan
    source.flux[4, 25, round(x)] = 90000
    gy, gx = np.indices((23, 23)) - 11
    psf = 1000 * np.exp(-(gx**2 + gy**2) / 8)
    parameters = np.tile(np.r_[psf.ravel(), 0.0, 0.0, 50.0], (24, 1))
    parameters[0] = np.nan
    monkeypatch.setattr(tglc, "Source_cut", lambda *args, **kwargs: source)
    monkeypatch.setattr(tglc, "_fit_epsf_series", lambda *args, **kwargs: parameters)

    lc = get_tglc_lc(**tglc_inputs, prior=prior, photometry="aperture", use_cache=False)
    np.testing.assert_array_equal(lc["cadence_num"], source.cadence)
    assert lc.time.format == "btjd"
    assert lc.meta["TGLCVER"] == "0.8.1"
    assert lc["tglc_flags"][0] & tglc.EPSF_FAILED
    assert lc["tglc_flags"][4] & tglc.SATURATED
    assert not np.any(lc["tglc_flags"] & tglc.HIGH_BACKGROUND)
    assert tglc.tglc_quality_mask(lc).sum() == 22
    assert np.isfinite(lc["cal_aper_flux"][1])
    assert np.isfinite(lc["cal_psf_flux"][1]) == (x > 2)

    if prior is not None and x > 2:
        tglc.epsf(
            source, local_directory=tmp_path, no_progress_bar=True, save_aper=True, prior=prior
        )
        (product,) = (tmp_path / "lc").glob("*.fits")
        with fits.open(product) as hdul:
            assert hdul[0].header["TGLCVER"] == "0.8.1"
            assert hdul[0].data.shape == (24, 5, 5)
            assert hdul[1].data["TGLC_flags"].dtype.itemsize == 4
            np.testing.assert_allclose(hdul[1].data["cal_aper_flux"], lc["cal_aper_flux"])
            np.testing.assert_allclose(hdul[1].data["aperture_flux_raw"], lc["aperture_flux_raw"])


def test_source_cut_uses_observation_epoch_and_real_cadences(monkeypatch):
    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [26, 26]
    wcs.wcs.cdelt = [-21 / 3600, 21 / 3600]
    wcs.wcs.crval = [20, 60]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    flux = np.full((3, 50, 50), 50.0)
    flux[1, 0, 1] = np.nan
    flux[:, 0, 0] = np.nan
    data = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="TIME", format="D", array=np.array([2200.0, 2200.1, 2200.2])),
            fits.Column(name="FLUX", format="2500D", dim="(50,50)", array=flux),
            fits.Column(name="FLUX_ERR", format="2500D", dim="(50,50)", array=np.ones_like(flux)),
            fits.Column(name="QUALITY", format="J", array=np.zeros(3, dtype=int)),
            fits.Column(name="CADENCENO", format="J", array=np.array([101, 0, 103])),
        ]
    )
    primary = fits.PrimaryHDU()
    primary.header.update({"SECTOR": 1, "CAMERA": 1, "CCD": 2})
    cutout = fits.HDUList([primary, data, fits.ImageHDU(flux[0], header=wcs.to_header())])
    gaia = Table(
        {
            "DESIGNATION": ["Gaia DR3 123", "Gaia DR3 456"],
            "ra": [20.0, 19.99],
            "dec": [60.0, 60.0],
            "ref_epoch": [2010.0, 2016.0],
            "pmra": [1000.0, 0.0],
            "pmdec": [0.0, 0.0],
            "phot_g_mean_mag": [11.0, 10.0],
            "phot_bp_mean_mag": [11.0, 10.0],
            "phot_rp_mean_mag": [11.0, 10.0],
        }
    )
    monkeypatch.setattr(tglc.Catalogs, "query_object", lambda *a, **kw: gaia[:1])
    monkeypatch.setattr(tglc.Catalogs, "query_region", lambda *a, **kw: gaia.copy())
    monkeypatch.setattr(tglc, "tic_advanced_search_position_rows", lambda **kw: Table())
    monkeypatch.setattr(
        tglc, "convert_gaia_id", lambda data: Table({"TIC": [1], "dr3_source_id": [123]})
    )
    monkeypatch.setattr(
        tglc.Tesscut, "get_sectors", lambda **kw: Table({"sector": [1], "camera": [1], "ccd": [2]})
    )
    monkeypatch.setattr(tglc.Tesscut, "get_cutouts", lambda **kw: [cutout])

    source = tglc.Source_cut(1, sector="first")
    ix = find_target_index(source)
    assert source.gaia[ix]["designation"] == "Gaia DR3 123"
    assert source.gaia[ix]["ra_epoch"] > source.gaia[ix]["ra"]
    assert source.gaia[ix]["sector_1_x"] < 25
    assert source.mask.mask[0, 0] and not source.mask.mask[0, 1]
    np.testing.assert_array_equal(source.cadence, [101, 0, 103])


def test_upstream_epsf_grid_center_matches_detector_center():
    source = SimpleNamespace(
        size=15,
        sector=1,
        gaia=Table({"sector_1_x": [7.0], "sector_1_y": [7.0], "tess_flux_ratio": [1.0]}),
    )
    matrix, _, over_size, _, _ = tglc.get_psf(source)
    center = over_size**2 // 2
    np.testing.assert_array_equal(
        np.flatnonzero(matrix[7 * source.size + 7, : over_size**2]), [center]
    )
    assert matrix[source.size**2 + center, center] == 0
