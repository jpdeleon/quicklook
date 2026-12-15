from types import SimpleNamespace

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from quicklook.apertures import field_width, footprint, plot_footprints
from quicklook.gaia_field import gaia_alias, target_dr4
from quicklook.tql import TessQuickLook


@pytest.mark.parametrize("key", ["SECTOR", "CAMPAIGN", "QUARTER", "FIELD"])
def test_edges_follow_selected_product_wcs(tmp_path, key):
    wcs = WCS(naxis=2)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    wcs.wcs.crpix = [2, 2]
    wcs.wcs.crval = [12, -30]
    wcs.wcs.cd = [[0, -0.005], [0.006, 0]]
    path = tmp_path / "lc.fits"
    aperture = fits.ImageHDU(
        np.array([[1, 3], [0, 3]], dtype=np.int16), header=wcs.to_header(), name="APERTURE"
    )
    fits.HDUList([fits.PrimaryHDU(), aperture]).writeto(path)
    label, sky = footprint(SimpleNamespace(meta={key: 5, "FILENAME": str(path)}))
    assert label == f"{key.title()} 5"
    assert sky.shape == (6, 2)
    x, y = wcs.world_to_pixel(sky)
    assert np.allclose([x.min(), x.max(), y.min(), y.max()], [0.5, 1.5, -0.5, 1.5])
    assert footprint(SimpleNamespace(meta={key: 6})) == (f"{key.title()} 6", None)
    target = SkyCoord(12, -30, unit="deg")
    footprints = [(label, sky), (f"{key.title()} 6", None)]
    fig, ax = plt.subplots()
    try:
        plot_footprints(ax, target, footprints, field_width(target, footprints), None, None, "DSS")
        assert "1/2 masks unavailable" in ax.get_title()
        legend = ax.get_legend()
        assert legend.texts[0].get_text() == label
        assert legend.numpoints == legend.scatterpoints == 1
        fig.canvas.draw()
        box = legend.get_window_extent().transformed(ax.transAxes.inverted())
        assert 0 <= box.x0 < 0.1 and 0 <= box.y0 < 0.1
    finally:
        plt.close(fig)


def test_gaia_release_and_ambiguous_neighbors():
    source = 5340164355037425408
    name, old = gaia_alias(["Gaia DR2 987", "Gaia DR3 123"])
    assert (name, old) == ("Gaia DR3 123", 123)
    field = pd.DataFrame(
        {"source_id": [source, source + 1], "distance": [0.002, 0.003], "ruwe": [1.0, 2.0]}
    )
    assert target_dr4(field, name, old) is None
    ql = TessQuickLook.__new__(TessQuickLook)
    ql.gaia_name, ql.gaiaid = name, old
    ql.target_coord = SkyCoord(22, 7, unit="deg")
    ql.tls_results = {}
    from unittest.mock import patch

    with patch("quicklook.tql.query_field", return_value=field.iloc[:1]):
        ql._gaia_neighbors(1 * u.arcmin)
    assert ql.tls_results["gaiaid"] == source
    assert ql.tls_results["gaia_name"] == f"Gaia DR4 {source}"
    assert ql.tls_results["gaia_ruwe"] == 1


def test_mast_observation_labels():
    ql = TessQuickLook.__new__(TessQuickLook)
    rows = pd.DataFrame(
        {
            "mission": [
                "TESS Sector 05",
                "K2 Campaign 12",
                "Kepler Quarter 02",
                "Field 7",
                "Survey Field 14",
                "unspecified",
            ]
        }
    )
    assert ql.get_unique_sectors(SimpleNamespace(table=rows)) == [2, 5, 7, 12, 14]


def test_archive_votable_keeps_large_ids(tmp_path, monkeypatch):
    from astropy.table import Table
    from quicklook.gaia_field import query_field

    path = tmp_path / "sources.xml"
    source_id = 5340164355037425409
    Table(
        {
            "SOURCE_ID": [source_id],
            "ra": [12.0],
            "dec": [-30.0],
            "phot_g_mean_mag": [15.0],
            "ruwe": [1.0],
            "frequency": [np.nan],
        }
    ).write(path, format="votable")
    monkeypatch.setattr("quicklook.gaia_field.download_file", lambda *args, **kwargs: path)
    field = query_field(SkyCoord(12, -30, unit="deg"), 1 * u.arcmin)
    assert target_dr4(field, None, None) == source_id
