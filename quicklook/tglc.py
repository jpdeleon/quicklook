"""TGLC 0.8.1 photometry adapted for the Quicklook TESScut fallback.

Upstream: https://github.com/TeHanHunter/TESS_Gaia_Light_Curve (v0.8.1)

MIT License

Copyright (c) 2022 Te Han

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

import json
import re
import sys
import numpy as np
import pickle
import os
import requests
from urllib.parse import quote as urlencode
import time
import warnings
import hashlib
import tempfile
import zipfile
from pathlib import Path
from dataclasses import dataclass

from loguru import logger

from astropy.wcs import WCS
import astropy.units as u
from astropy.table import Table, hstack, vstack, unique, MaskedColumn
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astroquery.gaia import Gaia
from astroquery.mast import Catalogs, Tesscut
from astroquery.utils.tap.core import TapPlus
from astropy.time import Time
from erfa import ErfaWarning
from scipy.linalg import lstsq
from scipy.ndimage import binary_dilation
from wotan import flatten
from tqdm.auto import trange

Gaia.ROW_LIMIT = -1
Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"  # TODO: dr3 MJD = 2457388.5, TBJD = 388.5

# astroquery's MAST service connection imposes a 600 s (10 min) request
# timeout by default, which aborts large TESScut FFI-cutout downloads and
# slow catalog queries mid-run. Raise it so TGLC jobs are not cut off.
_MAST_TIMEOUT = 3600
for _mast_client in (Catalogs, Tesscut):
    _conn = getattr(_mast_client, "_service_api_connection", None)
    if _conn is not None:
        _conn.TIMEOUT = _MAST_TIMEOUT


# Allowed TESScut cutout sizes (pixels) for get_tglc_lc.  The upper bound is
# set by TESScut itself, which rejects cutouts above 100 px with
# InvalidQueryError (checked Nov 2026 for sizes 101, 120 and 150).  MAST builds
# its TGLC HLSP from 150 px FFI cuts, so local fits always see a smaller field.
MIN_CUTSIZE = 50
MAX_CUTSIZE = 99


GAIA_TAP_SERVER = "https://gea.esac.esa.int/tap-server/tap"


def convert_gaia_id(catalogdata_tic, gaia_tap_server=GAIA_TAP_SERVER):
    """Crossmatch TIC DR2 identifiers, retaining unknown DR3 identities as masked.

    An unavailable or ambiguous bridge is not evidence that a DR2 identifier
    identifies the same DR3 source. Keep every valid input TIC/DR2 pair so the
    caller can distinguish an unknown match from a missing TIC record.
    """
    query = """
            SELECT dr2_source_id, dr3_source_id
            FROM gaiadr3.dr2_neighbourhood
            WHERE dr2_source_id IN {gaia_ids}
            """

    def _run_query(gaia_tuple):
        try:
            return Gaia.launch_job_async(query.format(gaia_ids=gaia_tuple)).get_results()
        except Exception as exc:
            logger.warning(
                f"Primary Gaia TAP crossmatch failed ({exc}). Retrying via mirror {gaia_tap_server}."
            )
            return (
                TapPlus(url=gaia_tap_server)
                .launch_job_async(query.format(gaia_ids=gaia_tuple))
                .get_results()
            )

    pairs = []
    for tic_id, gaia_id in zip(catalogdata_tic["ID"], catalogdata_tic["GAIA"]):
        if np.ma.is_masked(gaia_id) or np.ma.is_masked(tic_id):
            continue
        gaia_id = str(gaia_id).strip()
        if gaia_id.isdigit() and int(gaia_id) > 0:
            pairs.append((int(tic_id), int(gaia_id)))
    results = Table()
    results["dr2_source_id"] = np.array([pair[1] for pair in pairs], dtype=np.int64)
    results["dr3_source_id"] = MaskedColumn(np.zeros(len(pairs), dtype=np.int64), mask=True)
    results["TIC"] = np.array([pair[0] for pair in pairs], dtype=np.int64)
    gaia_ids = sorted({pair[1] for pair in pairs})
    matches = {}
    for start in range(0, len(gaia_ids), 10000):
        # A one-element Python tuple has a trailing comma, which is not valid
        # ADQL. These integers have already been validated above.
        gaia_tuple = "(" + ",".join(map(str, gaia_ids[start : start + 10000])) + ")"
        try:
            bridge = _run_query(gaia_tuple)
        except Exception as exc:
            logger.warning(
                f"Gaia DR2->DR3 crossmatch failed ({exc}); DR3 identities remain unknown."
            )
            continue
        for row in bridge:
            if not np.ma.is_masked(row["dr3_source_id"]):
                matches.setdefault(int(row["dr2_source_id"]), set()).add(int(row["dr3_source_id"]))
    for index, (_, dr2_id) in enumerate(pairs):
        candidates = matches.get(dr2_id, set())
        if len(candidates) == 1:
            results["dr3_source_id"][index] = next(iter(candidates))
    return results


MAST_QUERY_TIMEOUT = 180  # seconds per attempt
MAST_QUERY_ATTEMPTS = 4
MAST_QUERY_BACKOFF = 15  # seconds; doubles each retry


def mast_query(request):
    """Perform a MAST query.

    Parameters
    ----------
    request (dictionary): The MAST request json object

    Returns head,content where head is the response HTTP headers, and content is the returned data
    """

    # Base API url
    request_url = "https://mast.stsci.edu/api/v0/invoke"
    # Grab Python Version
    version = ".".join(map(str, sys.version_info[:3]))
    # Create Http Header Variables
    headers = {
        "Content-type": "application/x-www-form-urlencoded",
        "Accept": "text/plain",
        "User-agent": "python-requests/" + version,
    }
    # Encoding the request as a json string
    req_string = json.dumps(request)
    req_string = urlencode(req_string)
    # Perform the HTTP request; large TIC cone queries time out under load
    for attempt in range(1, MAST_QUERY_ATTEMPTS + 1):
        try:
            resp = requests.post(
                request_url,
                data="request=" + req_string,
                headers=headers,
                timeout=MAST_QUERY_TIMEOUT,
            )
            break
        except (requests.exceptions.Timeout, requests.exceptions.ConnectionError) as exc:
            if attempt == MAST_QUERY_ATTEMPTS:
                raise
            wait = MAST_QUERY_BACKOFF * 2 ** (attempt - 1)
            logger.warning(
                f"MAST query failed ({type(exc).__name__}); "
                f"retry {attempt}/{MAST_QUERY_ATTEMPTS - 1} in {wait:.0f} s"
            )
            time.sleep(wait)
    # Pull out the headers and response content
    head = resp.headers
    content = resp.content.decode("utf-8")
    return head, content


def mast_json2table(json_obj):
    data_table = Table()
    for col, atype in [(x["name"], x["type"]) for x in json_obj["fields"]]:
        if atype == "string":
            atype = "str"
        if atype == "boolean":
            atype = "bool"
        data_table[col] = np.array([x.get(col, None) for x in json_obj["data"]], dtype=atype)
    return data_table


def tic_advanced_search_position_rows(ra=1.0, dec=1.0, radius=0.5, limit_mag=16):
    request = {
        "service": "Mast.Catalogs.Filtered.Tic.Position.Rows",
        "format": "json",
        "params": {
            "columns": "ID, GAIA",
            "filters": [
                {
                    "paramName": "Tmag",
                    "values": [{"min": -10.0, "max": (limit_mag + 0.5)}],
                }
            ],
            "ra": ra,
            "dec": dec,
            "radius": radius,
        },
    }

    headers, out_string = mast_query(request)
    out_data = json.loads(out_string)
    return mast_json2table(out_data)


TGLC_VERSION = "0.8.1"
PROCESSING_VERSION = "spoc-0.8.0"
SOURCE_SCHEMA_VERSION = 2
MODEL_CATALOG_HALO = 6.0
HIGH_BACKGROUND = 1
EPSF_FAILED = 2
SATURATED = 4
APERTURE_INVALID = 8
PSF_INVALID = 16
NO_GOOD_REFERENCE = 32
DEFAULT_FIT_POWER = 1.4
DEFAULT_SATURATION_LIMIT = 80000.0
DEFAULT_SATURATION_DILATION = 1


def _numeric_column(catalog, name, default):
    if name not in catalog.colnames:
        return np.full(len(catalog), default, dtype=float)
    return np.asarray(np.ma.asarray(catalog[name], dtype=float).filled(np.nan))


def propagate_catalog_positions(catalog, time, default_ref_epoch=2016.0):
    """Return a copy with angular Gaia positions propagated to median finite TJD.

    ``ra`` and ``dec`` remain reference positions. ``ra_epoch``, ``dec_epoch``
    and ``position_epoch`` describe positions at the observation epoch; all
    epochs are Julian years. Missing proper-motion components are treated as
    zero, while the original catalog values remain available. Gaia DR3's J2016
    reference epoch is used only when a row does not supply ``ref_epoch``.
    Distances/radial velocities are not assumed; this is angular propagation.
    """
    times = np.asarray(time, dtype=float)
    finite_time = times[np.isfinite(times)]
    if not len(finite_time):
        raise ValueError("Cannot propagate catalog positions without a finite observation time")
    observed = Time(np.median(finite_time) + 2457000.0, format="jd", scale="tdb")
    result = catalog.copy(copy_data=True)
    ra = _numeric_column(catalog, "ra", np.nan)
    dec = _numeric_column(catalog, "dec", np.nan)
    epoch = _numeric_column(catalog, "ref_epoch", default_ref_epoch)
    epoch = np.where(np.isfinite(epoch), epoch, default_ref_epoch)
    pmra = _numeric_column(catalog, "pmra", np.nan)
    pmdec = _numeric_column(catalog, "pmdec", np.nan)
    valid = np.isfinite(ra) & np.isfinite(dec) & (np.abs(dec) <= 90)
    propagated_ra = np.full(len(result), np.nan)
    propagated_dec = np.full(len(result), np.nan)
    if np.any(valid):
        coordinates = SkyCoord(
            ra=ra[valid] * u.deg,
            dec=dec[valid] * u.deg,
            pm_ra_cosdec=np.nan_to_num(pmra[valid], nan=0.0, posinf=0.0, neginf=0.0) * u.mas / u.yr,
            pm_dec=np.nan_to_num(pmdec[valid], nan=0.0, posinf=0.0, neginf=0.0) * u.mas / u.yr,
            obstime=Time(epoch[valid], format="jyear", scale="tdb"),
        )
        # ERFA supplies a unit distance for angular-only propagation. This is
        # expected when no parallax/radial velocity has been requested.
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                message='ERFA function "pmsafe".*distance overridden',
                category=ErfaWarning,
            )
            propagated = coordinates.apply_space_motion(new_obstime=observed)
        propagated_ra[valid] = propagated.ra.deg
        propagated_dec[valid] = propagated.dec.deg
    result["ref_epoch"] = epoch
    result["ra_epoch"] = propagated_ra
    result["dec_epoch"] = propagated_dec
    result["position_epoch"] = np.full(len(result), observed.jyear)
    result["proper_motion_applied"] = valid & (np.isfinite(pmra) | np.isfinite(pmdec))
    return result


def in_model_catalog(x, y, shape, halo=MODEL_CATALOG_HALO):
    """Select finite centers whose PSF support can overlap a (height, width) image."""
    height, width = shape
    return (
        np.isfinite(x)
        & np.isfinite(y)
        & (x >= -halo)
        & (x <= width - 1 + halo)
        & (y >= -halo)
        & (y <= height - 1 + halo)
    )


def persistent_bad_pixels(flux):
    """Mask pixels that never have a finite sample, independent of brightness.

    Saturation and transient nonfinite samples belong to the per-cadence fit
    mask, not a percentile of the brightest source in the field.
    """
    flux = np.asarray(flux)
    if flux.ndim != 3 or flux.shape[0] == 0:
        raise ValueError("Expected a nonempty time series of 2D images")
    return ~np.any(np.isfinite(flux), axis=0)


def _normalize_tic_target(target):
    """Give equivalent TIC identifiers one query name and source-cache key."""
    if isinstance(target, (bool, np.bool_)):
        raise TypeError("A TIC identifier must be a positive integer, not a boolean.")
    if isinstance(target, (int, np.integer)):
        tic_id = int(target)
    elif isinstance(target, str):
        value = target.strip()
        if value.upper().startswith("TIC"):
            value = value[3:].strip()
            if not value.isdecimal():
                raise ValueError('Use a positive TIC identifier, for example "TIC 16005254".')
        elif not value.isdecimal():
            return target
        tic_id = int(value)
    else:
        return target
    if tic_id <= 0:
        raise ValueError("A TIC identifier must be a positive integer.")
    return f"TIC {tic_id}"


def _validated_cadence_numbers(values, length):
    """Validate identifiers, retaining -1 as unknown rather than inventing IDs."""
    numbers = np.ma.asarray(values, dtype=float).filled(np.nan)
    if numbers.ndim != 1 or len(numbers) != length:
        raise ValueError("Cadence identifiers must have one value per image")
    if np.any(np.isfinite(numbers) & ((numbers < -1) | (numbers != np.floor(numbers)))):
        raise ValueError("Cadence identifiers must be nonnegative integers or -1 for unknown")
    if np.any(np.isfinite(numbers) & (numbers > np.iinfo(np.int32).max)):
        raise ValueError("Cadence identifiers must fit the FITS 32-bit cadence column")
    result = np.full(length, -1, dtype=np.int64)
    valid = np.isfinite(numbers) & (numbers >= 0)
    result[valid] = numbers[valid].astype(np.int64)
    if len(np.unique(result[valid])) != np.count_nonzero(valid):
        raise ValueError("Repeated cadence identifiers do not uniquely identify images")
    return result


def _cutout_cadence_numbers(hdu, supplied=None):
    """Read actual FITS cadence identifiers, excluding TESScut zero placeholders.

    Some TESScut products contain a CADENCENO column filled entirely with zero.
    Repeated values are placeholders, not usable mission cadence identifiers.
    Missing identifiers stay -1; array row numbers are never substituted.
    """
    length = len(hdu.data)
    explicit = None if supplied is None else _validated_cadence_numbers(supplied, length)
    names = {name.upper(): name for name in hdu.columns.names}
    for name in ("FFIINDEX", "CADENCENO", "CADENCE"):
        if name not in names:
            continue
        values = np.asarray(hdu.data[names[name]], dtype=float).copy()
        null = hdu.columns[names[name]].null
        if null is not None:
            values[values == null] = np.nan
        try:
            numbers = _validated_cadence_numbers(values, length)
        except ValueError:
            continue
        # A sole zero still carries no evidence of a genuine identifier: this
        # occurs when a zero-filled TESScut table is subset to one row.
        if not np.any(numbers > 0):
            continue
        if explicit is not None and not np.array_equal(explicit, numbers):
            raise ValueError("Explicit cadence identifiers disagree with the FITS cadence column")
        return numbers, name
    if explicit is not None:
        return explicit, "supplied"
    return np.full(length, -1, dtype=np.int64), "unavailable"


def background_outliers(values, sigma=3):
    """Finite MAD outliers; a constant background is not an outlier."""
    values = np.asarray(values, dtype=float)
    valid = np.isfinite(values)
    result = np.zeros(values.shape, dtype=bool)
    if valid.any():
        deviation = np.abs(values - np.median(values[valid]))
        scale = 1.4826 * np.median(deviation[valid])
        result = valid & (deviation > 0) & (deviation >= sigma * scale)
    return result


def _hash_array(digest, array):
    """Hash values in a fixed byte order without copying the entire flux cube.

    FITS arrays are big-endian, while NumPy pickle restores native-endian
    arrays. Their scientific values must retain the same cache identity after
    the source-cache round trip. Preserve precision/dtype and normalize only
    byte order, one cadence at a time.
    """
    array = np.asarray(array)
    if array.dtype.hasobject:
        raise ValueError("Scientific cache inputs must be numeric arrays")
    canonical_dtype = array.dtype.newbyteorder("<")
    digest.update(str((array.shape, canonical_dtype.str)).encode("ascii"))
    if array.ndim == 0:
        digest.update(np.asarray(array, dtype=canonical_dtype).tobytes())
    else:
        for row in array:
            digest.update(np.ascontiguousarray(row, dtype=canonical_dtype).tobytes())


def epsf_fingerprint(source, design_matrix, config):
    """Identify exact pixels, cadences, model, mask, and fit settings."""
    digest = hashlib.sha256()
    metadata = dict(
        config,
        processing_version=PROCESSING_VERSION,
        sector=int(source.sector),
        camera=int(source.camera),
        ccd=int(source.ccd),
        units="electron/s",
    )
    digest.update(json.dumps(metadata, sort_keys=True, allow_nan=False).encode())
    for array in (
        source.time,
        source.cadence,
        source.flux,
        np.ma.getmaskarray(source.mask),
        design_matrix,
    ):
        _hash_array(digest, array)
    if getattr(source, "pixel_mask", None) is not None:
        _hash_array(digest, source.pixel_mask)
    return digest.hexdigest()


def load_epsf_cache(path, fingerprint, shape):
    """Return a matching coefficient array; ignore legacy/corrupt caches."""
    try:
        with np.load(path, allow_pickle=False) as cache:
            if str(cache["fingerprint"]) != fingerprint:
                return None
            parameters = cache["e_psf"]
            if parameters.shape != shape or parameters.dtype.kind not in "fc":
                return None
            return parameters
    except (OSError, ValueError, KeyError, EOFError, zipfile.BadZipFile):
        return None


def save_epsf_cache(path, parameters, fingerprint, config):
    """Write via a temporary file so interrupted fits cannot look complete."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".npz", delete=False) as stream:
            temporary = Path(stream.name)
            np.savez(
                stream,
                e_psf=parameters,
                fingerprint=fingerprint,
                metadata=json.dumps(
                    dict(config, processing_version=PROCESSING_VERSION),
                    sort_keys=True,
                    allow_nan=False,
                ),
            )
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def _gaia_dr3_catalog(coord, radius):
    columns = (
        "designation",
        "phot_g_mean_mag",
        "phot_bp_mean_mag",
        "phot_rp_mean_mag",
        "ra",
        "dec",
        "pmra",
        "pmdec",
        "ref_epoch",
    )
    for attempt in range(3):
        try:
            table = Catalogs.query_region(coord, radius=radius, catalog="gaiadr3")
            break
        except Exception as exc:
            logger.warning(f"MAST Gaia DR3 query failed ({attempt + 1}/3): {exc}")
            if attempt < 2:
                time.sleep(10)
    else:
        ra, dec = coord.icrs.ra.deg, coord.icrs.dec.deg
        query = (
            f"SELECT {', '.join(columns)} FROM gaiadr3.gaia_source "
            f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra}, {dec}, {radius.to_value(u.deg)}))"
        )
        logger.info(f"Retrying Gaia DR3 query via {GAIA_TAP_SERVER}.")
        table = TapPlus(url=GAIA_TAP_SERVER).launch_job_async(query).get_results()
    names = {name.lower(): name for name in table.colnames}
    for column in columns:
        original = names.get(column)
        if original is not None and original != column:
            table.rename_column(original, column)
    return table[[column for column in columns if column in table.colnames]]


class Source(object):
    def __init__(
        self,
        x=0,
        y=0,
        flux=None,
        time=None,
        wcs=None,
        quality=None,
        mask=None,
        exposure=1800,
        sector=0,
        size=150,
        camera=1,
        ccd=1,
        cadence=None,
    ):
        """
        Source object that includes all data from TESS and Gaia DR3
        :param x: int, required
        starting horizontal pixel coordinate
        :param y: int, required
        starting vertical pixel coordinate
        :param flux: np.ndarray, required
        3d data cube, the time series of a all FFI from a CCD
        :param time: np.ndarray, required
        1d array of time
        :param wcs: astropy.wcs.wcs.WCS, required
        WCS Keywords of the TESS FFI
        :param sector: int, required
        TESS sector number
        :param size: int, optional
        the side length in pixel  of TESScut image
        :param camera: int, optional
        camera number
        :param ccd: int, optional
        CCD number
        :param cadence: list, required
        list of cadences of TESS FFI
        """
        super(Source, self).__init__()
        if cadence is None:
            cadence = []
        if quality is None:
            quality = []
        if wcs is None:
            wcs = []
        if time is None:
            time = []
        if flux is None:
            flux = []

        self.size = size
        self.sector = sector
        self.camera = camera
        self.ccd = ccd
        self.cadence = cadence
        self.quality = quality
        self.exposure = exposure
        self.wcs = wcs
        self.transient = None
        self.source_schema_version = SOURCE_SCHEMA_VERSION
        co1 = (size - 1) / 4
        co2 = 3 * (size - 1) / 4
        catalog_1 = self.search_gaia(x, y, co1, co1)
        catalog_2 = self.search_gaia(x, y, co1, co2)
        catalog_3 = self.search_gaia(x, y, co2, co1)
        catalog_4 = self.search_gaia(x, y, co2, co2)
        catalogdata = vstack([catalog_1, catalog_2, catalog_3, catalog_4], join_type="exact")
        catalogdata = unique(catalogdata, keys="designation")
        coord = wcs.pixel_to_world([x + (size - 1) / 2 + 44], [y + (size - 1) / 2])[0].to_string()
        ra = float(coord.split()[0])
        dec = float(coord.split()[1])
        catalogdata_tic = tic_advanced_search_position_rows(
            ra=ra, dec=dec, radius=(self.size + 2) * 21 * 0.707 / 3600
        )
        # print(f'no_of_stars={len(catalogdata_tic)}, camera={camera}, ccd={ccd}: ra={ra}, dec={dec}, radius={(self.size + 2) * 21 * 0.707 / 3600}')
        self.tic = convert_gaia_id(catalogdata_tic)
        self.flux = flux[:, y : y + size, x : x + size]
        self.mask = (
            mask[y : y + size, x : x + size] if mask is not None else np.ones(self.flux.shape[1:])
        )
        self.time = np.array(time)
        self.mask = np.ma.masked_array(
            np.asarray(self.mask),
            mask=np.ma.getmaskarray(self.mask) | persistent_bad_pixels(self.flux),
        )
        catalogdata = propagate_catalog_positions(catalogdata, self.time)
        ra_arr = catalogdata["ra_epoch"]
        dec_arr = catalogdata["dec_epoch"]
        coords = np.column_stack([ra_arr, dec_arr])
        pixels = self.wcs.all_world2pix(coords, 0, quiet=True)
        x_gaia = pixels[:, 0] - x - 44
        y_gaia = pixels[:, 1] - y

        # Vectorized magnitude and in_frame computation
        g_mag = _numeric_column(catalogdata, "phot_g_mean_mag", np.nan)
        bp_mag = _numeric_column(catalogdata, "phot_bp_mean_mag", np.nan)
        rp_mag = _numeric_column(catalogdata, "phot_rp_mean_mag", np.nan)
        dif = bp_mag - rp_mag
        tess_mag = g_mag - 0.00522555 * dif**3 + 0.0891337 * dif**2 - 0.633923 * dif + 0.0324473
        nan_tess = np.isnan(tess_mag)
        tess_mag = np.where(nan_tess, g_mag - 0.430, tess_mag)

        in_frame = (
            np.isfinite(g_mag)
            & (g_mag < 25)
            & in_model_catalog(x_gaia, y_gaia, self.flux.shape[1:])
        )
        if not in_frame.any():
            raise ValueError("No usable Gaia DR3 sources overlap the image and its PSF halo.")

        tess_flux = 10 ** (-tess_mag / 2.5)
        t = Table()
        t["tess_mag"] = tess_mag[in_frame]
        t["tess_flux"] = tess_flux[in_frame]
        t["tess_flux_ratio"] = tess_flux[in_frame] / np.nanmax(tess_flux[in_frame])
        t[f"sector_{self.sector}_x"] = x_gaia[in_frame]
        t[f"sector_{self.sector}_y"] = y_gaia[in_frame]
        catalogdata = hstack([catalogdata[in_frame], t])
        catalogdata.sort("tess_mag")
        self.gaia = catalogdata

    def search_gaia(self, x, y, co1, co2):
        coord = self.wcs.pixel_to_world([x + co1 + 44], [y + co2])[0]
        radius = u.Quantity(
            (self.size / 2 + 2 * MODEL_CATALOG_HALO) * 21 / np.sqrt(2) / 3600, u.deg
        )
        return _gaia_dr3_catalog(coord, radius)


class Source_cut(object):
    def __init__(
        self,
        name,
        size=50,
        sector=None,
        cadence=None,
        limit_mag=None,
        transient=None,
    ):
        """
        Source_cut object that includes all data from TESS and Gaia DR3
        :param name: str, required
        Target identifier (e.g. "NGC 7654" or "M31"),
        or coordinate in the format of ra dec (e.g. '351.40691 61.646657')
        :param size: int, optional
        The side length in pixel  of TESScut image
        :param cadence: list, required
        list of cadences of TESS FFI
        """
        super(Source_cut, self).__init__()
        if cadence is None:
            cadence = []
        if size < 25:
            logger.warning("FFI cut size too small, try at least 25*25")
        target_name = _normalize_tic_target(name)
        if not isinstance(target_name, str):
            raise TypeError("Target must be a name or a TIC identifier.")
        self.requested_target = target_name
        self.name = (
            target_name.replace("TIC ", "TIC", 1) if target_name.startswith("TIC ") else target_name
        )
        self.limit_mag = limit_mag
        self.source_schema_version = SOURCE_SCHEMA_VERSION
        self._provided_cadence = cadence if len(cadence) else None
        self._provided_cadence_sector = None
        self.size = size
        self.sector = 0
        self.wcs = []
        self.time = []
        self.flux = []
        self.flux_err = []
        self.gaia = []
        self.cadence = cadence
        self.quality = []
        self.mask = []
        self.transient = transient

        target = None
        for radius_factor in (1, 5):
            try:
                target = Catalogs.query_object(
                    self.name,
                    radius=radius_factor * 21 * 0.707 / 3600,
                    catalog="Gaia",
                    version=2,
                )
            except requests.exceptions.RequestException:
                if radius_factor == 5:
                    raise
            if target is not None and len(target):
                break
        if target is None or not len(target):
            raise ValueError(f"MAST could not resolve target {target_name!r}.")
        ra = target[0]["ra"]
        dec = target[0]["dec"]
        # Remember where the requested target is: self.gaia is sorted by
        # brightness, so its first row is not necessarily the target.
        self.target_ra = float(ra)
        self.target_dec = float(dec)
        coord = SkyCoord(ra=ra, dec=dec, unit=(u.degree, u.degree), frame="icrs")
        radius = u.Quantity((self.size + 2 * MODEL_CATALOG_HALO) * 21 / np.sqrt(2) / 3600, u.deg)
        logger.info(f"Target Gaia: {target[0].get('designation', target_name)}")
        catalogdata = _gaia_dr3_catalog(coord, radius)
        logger.info(f"Found {len(catalogdata)} Gaia DR3 objects.")
        catalogdata_tic = tic_advanced_search_position_rows(
            ra=ra,
            dec=dec,
            radius=(self.size + 2) * 21 * 0.707 / 3600,
            limit_mag=16 if limit_mag is None else limit_mag,
        )
        logger.info(f"Found {len(catalogdata_tic)} TIC objects.")
        self.tic = convert_gaia_id(catalogdata_tic)
        self.target_tic = int(target_name[4:]) if target_name.startswith("TIC ") else None
        logger.info("Querying TESScut sector table...")
        sector_table = Tesscut.get_sectors(coordinates=coord)
        if len(sector_table) == 0:
            raise ValueError(f"TESS has not observed {target_name!r}.")
        if sector == "first":
            sector = sector_table["sector"][0]
        elif sector == "last":
            sector = sector_table["sector"][-1]

        cut_kwargs = {"coordinates": coord, "size": self.size, "product": "SPOC"}
        if sector is not None:
            cut_kwargs["sector"] = sector

        logger.info(
            f"Downloading TESScut FFI cutout ({self.size}x{self.size} px"
            f"{f', sector {sector}' if sector is not None else ', all sectors'})..."
        )
        hdulist = None
        for attempt in range(3):
            try:
                hdulist = Tesscut.get_cutouts(**cut_kwargs)
                break
            except Exception as e:
                logger.warning(f"TESScut download failed (attempt {attempt + 1}/3): {e}")
                if attempt < 2:
                    # Retry with a smaller cutout on timeout
                    if "imeout" in str(e) and cut_kwargs["size"] > 15:
                        cut_kwargs["size"] = max(15, cut_kwargs["size"] // 2)
                        self.size = cut_kwargs["size"]
                        logger.info(
                            f"Retrying with reduced cutout size {self.size}x{self.size} px..."
                        )
                    time.sleep(5)
                else:
                    raise
        if not hdulist:
            raise ValueError(f"TESScut returned no cutouts for {target_name!r}, sector {sector}.")
        self.catalogdata = catalogdata
        self.sector_table = sector_table
        self.camera = int(sector_table[0]["camera"])
        self.ccd = int(sector_table[0]["ccd"])
        self.hdulist = hdulist
        sector_list = []
        for i in range(len(hdulist)):
            sector_list.append(hdulist[i][0].header["SECTOR"])
        self.sector_list = sector_list
        if sector is None:
            self.select_sector(sector=self.sector_list[0])
        else:
            self.select_sector(sector=sector)

    def select_sector(self, sector=1):
        """
        select sector to use if target is in multi-sectors
        :param sector: int, required
        TESS sector number
        """
        if self.sector == sector:
            logger.info(f"Already in sector {sector}.")
            return
        elif sector not in self.sector_table["sector"]:
            logger.warning(
                f"Sector {sector} does not cover this region. Please refer to sector table."
            )
            return

        if sector not in self.sector_list:
            raise ValueError(f"No TESScut image was returned for sector {sector}.")
        index = self.sector_list.index(sector)
        hdu = self.hdulist[index]
        self.camera = int(hdu[0].header["CAMERA"])
        self.ccd = int(hdu[0].header["CCD"])
        wcs = WCS(hdu[2].header)
        data_time = hdu[1].data["TIME"]
        data_flux = hdu[1].data["FLUX"]
        data_flux_err = hdu[1].data["FLUX_ERR"]
        data_quality = hdu[1].data["QUALITY"]
        supplied = getattr(self, "_provided_cadence", None)
        if supplied is not None and self._provided_cadence_sector not in (None, sector):
            raise ValueError("An explicit cadence array applies to only one sector.")
        self.cadence, self.cadence_origin = _cutout_cadence_numbers(hdu[1], supplied)
        if supplied is not None:
            self._provided_cadence_sector = sector
        self.sector = sector
        self.wcs = wcs
        self.time = data_time
        self.flux = data_flux
        self.flux_err = data_flux_err
        self.quality = data_quality
        self.mask = np.ma.masked_array(
            np.ones(data_flux.shape[1:]), mask=persistent_bad_pixels(data_flux)
        )

        gaia_targets = self.catalogdata.copy(copy_data=True)
        if self.transient is not None:
            name, ra, dec = self.transient
            gaia_targets.add_row(
                {
                    "designation": name,
                    "ra": ra,
                    "dec": dec,
                    "pmra": 0,
                    "pmdec": 0,
                    "phot_g_mean_mag": 20,
                    "phot_bp_mean_mag": 20,
                    "phot_rp_mean_mag": 20,
                }
            )
        gaia_targets = propagate_catalog_positions(gaia_targets, self.time)
        coords = np.column_stack([gaia_targets["ra_epoch"], gaia_targets["dec_epoch"]])
        valid_coords = np.isfinite(coords).all(axis=1)
        pixels = np.full_like(coords, np.nan)
        pixels[valid_coords] = self.wcs.all_world2pix(coords[valid_coords], 0, quiet=True)
        x_gaia, y_gaia = pixels.T

        # Vectorized magnitude and in_frame computation
        g_mag = _numeric_column(gaia_targets, "phot_g_mean_mag", np.nan)
        bp_mag = _numeric_column(gaia_targets, "phot_bp_mean_mag", np.nan)
        rp_mag = _numeric_column(gaia_targets, "phot_rp_mean_mag", np.nan)
        dif = bp_mag - rp_mag
        tess_mag = g_mag - 0.00522555 * dif**3 + 0.0891337 * dif**2 - 0.633923 * dif + 0.0324473
        nan_tess = np.isnan(tess_mag)
        tess_mag = np.where(nan_tess, g_mag - 0.430, tess_mag)

        in_frame = (
            np.isfinite(g_mag)
            & (g_mag < 25)
            & in_model_catalog(x_gaia, y_gaia, data_flux.shape[1:])
        )
        if not in_frame.any():
            raise ValueError("No usable Gaia DR3 sources overlap the cutout and its PSF halo.")
        tess_flux = 10 ** (-tess_mag / 2.5)
        t = Table()
        t["tess_mag"] = tess_mag[in_frame]
        t["tess_flux"] = tess_flux[in_frame]
        t["tess_flux_ratio"] = tess_flux[in_frame] / np.max(tess_flux[in_frame])
        t[f"sector_{self.sector}_x"] = x_gaia[in_frame]
        t[f"sector_{self.sector}_y"] = y_gaia[in_frame]
        gaia_targets = hstack([gaia_targets[in_frame], t])
        if self.transient is not None:
            gaia_targets["tess_flux"][
                np.where(gaia_targets["designation"] == self.transient[0])[0][0]
            ] = 0
        gaia_targets.sort("tess_mag")
        self.gaia = gaia_targets


def ffi_cut(
    target="",
    local_directory="",
    size=90,
    sector=None,
    limit_mag=None,
    transient=None,
):
    """
    Function to generate Source_cut objects
    :param target: string, required
    target name
    :param local_directory: string, required
    output directory
    :param size: int, required
    FFI cut side length
    :param sector: int, required
    TESS sector number
    :return: tglc.ffi_cut.Source_cut
    """
    target = _normalize_tic_target(target)
    source_name = f"source_{_cache_label(target)}_{sector}_size{size}.pkl"
    cache_path = Path(local_directory) / "source" / source_name
    source = _load_source_cache(cache_path, target, size, limit_mag, sector, transient)
    if source is None:
        source = Source_cut(
            target, size=size, sector=sector, limit_mag=limit_mag, transient=transient
        )
        if source.size == size:
            _save_source_cache(cache_path, source)
    return source


PRIMARY_MISSION_LAST_SECTOR = 26
FIRST_EXTENSION_LAST_SECTOR = 55


def _ffi_exposure(sector):
    """FFI cadence in seconds: 30 min, then 10 min, then 200 s from sector 56."""
    if sector <= PRIMARY_MISSION_LAST_SECTOR:
        return 1800
    if sector <= FIRST_EXTENSION_LAST_SECTOR:
        return 600
    return 200


def lc_output(
    source,
    local_directory="",
    index=0,
    time=None,
    psf_lc=None,
    cal_psf_lc=None,
    aper_lc=None,
    cal_aper_lc=None,
    bg=None,
    tess_flag=None,
    tglc_flag=None,
    cadence=None,
    aperture=None,
    cut_x=None,
    cut_y=None,
    star_x=2,
    star_y=2,
    x_aperture=None,
    y_aperture=None,
    near_edge=False,
    local_bg=None,
    save_aper=False,
    portion=1,
    prior=None,
    transient=None,
    target_5x5=None,
    field_stars_5x5=None,
    psf_local_bg=None,
    raw_aper_lc=None,
    raw_psf_lc=None,
    fit_fingerprint=None,
):
    """
    lc output to .FITS file in MAST HLSP standards
    :param tglc_flag: np.array(), required
    TGLC quality flags
    :param source: tglc.ffi_cut.Source or tglc.ffi_cut.Source_cut, required
    Source or Source_cut object
    :param local_directory: string, required
    output directory
    :param index: int, required
    star index
    :param time: list, required
    epochs of FFI
    :param lc: list, required
    ePSF light curve fluxes
    :param cal_lc: list, required
    ePSF light curve fluxes, detrended
    :param cadence: list, required
    list of cadences of TESS FFI
    :return:
    """
    if transient is None:
        objid = [int(s) for s in (source.gaia[index]["designation"]).split() if s.isdigit()][0]
    else:
        objid = transient[0]
    if np.isnan(source.gaia[index]["phot_bp_mean_mag"]) or np.ma.is_masked(
        source.gaia[index]["phot_bp_mean_mag"]
    ):
        gaia_bp = "NaN"
    else:
        gaia_bp = source.gaia[index]["phot_bp_mean_mag"]
    if np.isnan(source.gaia[index]["phot_rp_mean_mag"]) or np.ma.is_masked(
        source.gaia[index]["phot_rp_mean_mag"]
    ):
        gaia_rp = "NaN"
    else:
        gaia_rp = source.gaia[index]["phot_rp_mean_mag"]
    psf_err = _fits_number(_mad_scatter(psf_lc))
    aper_err = _fits_number(_mad_scatter(aper_lc))
    cal_psf_err = _fits_number(_mad_scatter(cal_psf_lc))
    cal_aper_err = _fits_number(_mad_scatter(cal_aper_lc))
    try:
        ticid = str(source.tic["TIC"][np.where(source.tic["dr3_source_id"] == objid)][0])
    except (IndexError, KeyError, TypeError) as e:
        logger.debug(f"TIC ID lookup failed for {objid}: {e}")
        ticid = ""
    try:
        raw_flux = np.nanmedian(source.flux[:, star_y, star_x])
    except (IndexError, ValueError) as e:
        logger.debug(f"Raw flux extraction failed: {e}")
        raw_flux = None
    if save_aper:
        primary_hdu = fits.PrimaryHDU(aperture)
    else:
        primary_hdu = fits.PrimaryHDU()
    # Simulated star images based on ePSF, used to estimate contamination ratio and others
    image_data = np.zeros((3, 5, 5))
    image_data[0] = target_5x5
    image_data[1] = field_stars_5x5
    # This is the pixel-wise contamination ratio
    image_data[2] = np.divide(
        image_data[1],
        image_data[0],
        out=np.full((5, 5), np.nan),
        where=np.isfinite(image_data[0]) & (image_data[0] != 0),
    )
    image_hdu = fits.ImageHDU(data=image_data)

    primary_hdu.header = fits.Header(
        cards=[
            fits.Card("SIMPLE", True, "conforms to FITS standard"),
            fits.Card("EXTEND", True),
            fits.Card("NEXTEND", 2, "number of standard extensions"),
            fits.Card("EXTNAME", "PRIMARY", "name of extension"),
            fits.Card(
                "EXTDATA",
                "aperture",
                "decontaminated FFI cut for aperture photometry",
            ),
            fits.Card("EXTVER", 1, "extension version"),
            fits.Card("TIMESYS", "TDB", "TESS Barycentric Dynamical Time"),
            fits.Card("BUNIT", "e-/s", "flux unit"),
            fits.Card("STAR_X", x_aperture, "star x position in cut"),
            fits.Card("STAR_Y", y_aperture, "star y position in cut"),
            fits.Card("COMMENT", "hdul[0].data[:,star_y,star_x]=lc"),
            fits.Card(
                "ORIGIN",
                "UCSB/TGLC",
                "institution responsible for creating this file",
            ),
            fits.Card("TELESCOP", "TESS", "telescope"),
            fits.Card("INSTRUME", "TESS Photometer", "detector type"),
            fits.Card("FILTER", "TESS", "the filter used for the observations"),
            fits.Card(
                "OBJECT",
                source.gaia[index]["designation"],
                "string version of Gaia DR3 ID",
            ),
            fits.Card("GAIADR3", objid, "integer version of Gaia DR3 ID"),
            fits.Card("TICID", ticid, "TESS Input Catalog ID"),
            fits.Card("SECTOR", source.sector, "observation sector"),
            fits.Card("CAMERA", source.camera, "camera No."),
            fits.Card("CCD", source.ccd, "CCD No."),
            fits.Card("CUT_x", cut_x, "FFI cut x index"),
            fits.Card("CUT_y", cut_y, "FFI cut y index"),
            fits.Card("CUTSIZE", source.size, "FFI cut size"),
            fits.Card("RADESYS", "ICRS", "reference frame of celestial coordinates"),
            fits.Card(
                "RA_OBJ",
                source.gaia[index]["ra"],
                "[deg] right ascension, Gaia epoch J2016",
            ),
            fits.Card(
                "DEC_OBJ",
                source.gaia[index]["dec"],
                "[deg] declination, Gaia epoch J2016",
            ),
            fits.Card(
                "TESSMAG",
                source.gaia[index]["tess_mag"],
                "TESS magnitude, fitted by Gaia DR3 bands",
            ),
            fits.Card(
                "GAIA_G",
                source.gaia[index]["phot_g_mean_mag"],
                "Gaia DR3 g band magnitude",
            ),
            fits.Card("GAIA_bp", gaia_bp, "Gaia DR3 bp band magnitude"),
            fits.Card("GAIA_rp", gaia_rp, "Gaia DR3 rp band magnitude"),
            fits.Card("RAWFLUX", _fits_number(raw_flux), "median flux of raw FFI"),
            fits.Card(
                "CONTAMRT",
                _fits_number(_contamination(image_data[0], image_data[1])),
                "contamination ratio of default 3*3 aperture",
            ),
            fits.Card("CALIB", "TGLC", "pipeline used for image calibration"),
        ]
    )
    primary_hdu.header["TGLCVER"] = TGLC_VERSION
    primary_hdu.header["PROCVER"] = PROCESSING_VERSION
    if fit_fingerprint is not None:
        primary_hdu.header["FITSHASH"] = fit_fingerprint
    if save_aper:
        primary_hdu.update_header()
        primary_hdu.header.comments["NAXIS1"] = "Time (hdul[1].data['time'])"
        primary_hdu.header.comments["NAXIS2"] = "x size of cut"
        primary_hdu.header.comments["NAXIS3"] = "y size of cut"

    finite_time = np.asarray(time)[np.isfinite(time)]
    if not finite_time.size:
        raise ValueError("Cannot export a TGLC light curve without finite times.")
    t_start, t_stop = finite_time.min(), finite_time.max()
    exposure_time = _ffi_exposure(source.sector)
    c1 = fits.Column(name="time", array=np.array(time), format="D")
    c2 = fits.Column(name="psf_flux", array=np.array(psf_lc), format="E")  # psf factor
    # c3 = fits.Column(name='psf_flux_err',
    #                  array=1.4826 * np.median(np.abs(psf_lc - np.median(psf_lc))) * np.ones(len(psf_lc)), format='E')
    c4 = fits.Column(name="aperture_flux", array=_correct_aperture(aper_lc, portion), format="E")
    # c5 = fits.Column(name='aperture_flux_err',
    #                  array=1.4826 * np.median(np.abs(aper_lc - np.median(aper_lc))) * np.ones(len(aper_lc)), format='E')
    c6 = fits.Column(name="cal_psf_flux", array=np.array(cal_psf_lc), format="E")
    # c7 = fits.Column(name='cal_psf_flux_err',
    #                  array=1.4826 * np.median(np.abs(cal_psf_lc - np.median(cal_psf_lc))) * np.ones(len(cal_psf_lc)),
    #                  format='E')
    c8 = fits.Column(name="cal_aper_flux", array=np.array(cal_aper_lc), format="E")
    # c9 = fits.Column(name='cal_aper_flux_err',
    #                  array=1.4826 * np.median(np.abs(cal_aper_lc - np.median(cal_aper_lc))) * np.ones(len(cal_aper_lc)),
    #                  format='E')
    c10 = fits.Column(name="background", array=bg, format="E")  # add tilt
    if cadence is None or len(cadence) == 0:
        cadence = np.full(len(time), -1, dtype=np.int32)
    c11 = fits.Column(name="cadence_num", array=np.array(cadence), format="J", null=-1)
    c12 = fits.Column(name="TESS_flags", array=np.array(tess_flag, dtype=np.int32), format="J")
    c13 = fits.Column(name="TGLC_flags", array=np.array(tglc_flag, dtype=np.int32), format="J")
    columns = [c1, c2, c4, c6, c8, c10, c11, c12, c13]
    if raw_aper_lc is not None:
        columns.append(fits.Column(name="aperture_flux_raw", array=raw_aper_lc, format="E"))
    if raw_psf_lc is not None:
        columns.append(fits.Column(name="psf_flux_raw", array=raw_psf_lc, format="E"))
    table_hdu = fits.BinTableHDU.from_columns(columns)
    table_hdu.header.append(("INHERIT", "T", "inherit the primary header"), end=True)
    table_hdu.header.append(("EXTNAME", "LIGHTCURVE", "name of extension"), end=True)
    table_hdu.header.append(
        ("EXTVER", 1, "extension version"),
        end=True,  # TODO: version?
    )
    table_hdu.header.append(("TELESCOP", "TESS", "telescope"), end=True)
    table_hdu.header.append(("INSTRUME", "TESS Photometer", "detector type"), end=True)
    table_hdu.header.append(("FILTER", "TESS", "the filter used for the observations"), end=True)
    table_hdu.header.append(
        (
            "OBJECT",
            source.gaia[index]["designation"],
            "string version of Gaia DR3 ID",
        ),
        end=True,
    )
    table_hdu.header.append(("GAIADR3", objid, "integer version of GaiaDR3 designation"), end=True)
    table_hdu.header.append(
        ("RADESYS", "ICRS", "reference frame of celestial coordinates"),
        end=True,
    )
    table_hdu.header.append(
        ("RA_OBJ", source.gaia[index]["ra"], "[deg] right ascension, Gaia epoch J2016"),
        end=True,
    )
    table_hdu.header.append(
        ("DEC_OBJ", source.gaia[index]["dec"], "[deg] declination, Gaia epoch J2016"),
        end=True,
    )
    table_hdu.header.append(
        ("TIMEREF", "SOLARSYSTEM", "barycentric correction applied to times"),
        end=True,
    )
    table_hdu.header.append(("TASSIGN", "SPACECRAFT", "where time is assigned"), end=True)
    table_hdu.header.append(("BJDREFI", 2457000, "integer part of BJD reference date"), end=True)
    table_hdu.header.append(("BJDREFR", 0.0, "fraction of the day in BJD reference date"), end=True)
    table_hdu.header.append(("TIMESYS", "TDB", "TESS Barycentric Dynamical Time"), end=True)
    table_hdu.header.append(("TIMEUNIT", "d", "time unit for TIME"), end=True)
    # table_hdu.header.append(('BUNIT', 'e-/s', 'psf_flux unit'), end=True)
    table_hdu.header.append(("TELAPS", t_stop - t_start, "[d] TSTOP-TSTART"), end=True)
    table_hdu.header.append(("TSTART", t_start, "[d] observation start time in TBJD"), end=True)
    table_hdu.header.append(("TSTOP", t_stop, "[d] observation end time in TBJD"), end=True)
    table_hdu.header.append(
        ("MJD_BEG", t_start + 56999.5, "[d] start time in barycentric MJD"),
        end=True,
    )
    table_hdu.header.append(
        ("MJD_END", t_stop + 56999.5, "[d] end time in barycentric MJD"),
        end=True,
    )
    table_hdu.header.append(
        (
            "TIMEDEL",
            (t_stop - t_start) / len(source.time),
            "[d] time resolution of data",
        ),
        end=True,
    )
    table_hdu.header.append(("XPTIME", exposure_time, "[s] exposure time"), end=True)
    table_hdu.header.append(("PSF_ERR", psf_err, "[e-/s] PSF flux error"), end=True)
    table_hdu.header.append(("APER_ERR", aper_err, "[e-/s] aperture flux error"), end=True)
    table_hdu.header.append(("CPSF_ERR", cal_psf_err, "[e-/s] calibrated PSF flux error"), end=True)
    table_hdu.header.append(
        ("CAPE_ERR", cal_aper_err, "[e-/s] calibrated aperture flux error"),
        end=True,
    )
    table_hdu.header.append(("NEAREDGE", near_edge, "distance to edges of FFI <= 2"), end=True)
    table_hdu.header.append(
        ("LOC_BG", _fits_number(local_bg), "[e-/s] locally modified background"), end=True
    )
    table_hdu.header["PSF_BG"] = _fits_number(psf_local_bg)
    table_hdu.header["PORTION"] = _fits_number(portion)
    table_hdu.header.append(("COMMENT", "TRUE_BG = hdul[1].data['background'] + LOC_BG"), end=True)
    table_hdu.header.append(("WOTAN_WL", 1, "wotan detrending window length"), end=True)
    table_hdu.header.append(("WOTAN_MT", "biweight", "wotan detrending method"), end=True)
    if isinstance(prior, float):
        table_hdu.header.append(("PRIOR", prior, "prior of field stars"), end=True)

    hdul = fits.HDUList([primary_hdu, table_hdu, image_hdu])
    hdul.writeto(
        Path(local_directory)
        / f"hlsp_tglc_tess_ffi_gaiaid-{objid}-s{source.sector:04d}-cam{source.camera}-ccd{source.ccd}_tess_v2_llc.fits",
        overwrite=True,
    )
    return


def build_pixel_mask(
    flux,
    base_mask=None,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
):
    """Return pixels unsuitable for a linear PSF fit.

    ``saturation_limit`` is a rate in e-/s, independent of FFI integration time.
    The default is a conservative 80% of approximately 200,000 electrons per
    two-second detector integration; it is configurable pending detector-specific
    validation. ``None`` disables saturation detection. Saturated pixels and
    their immediate neighbors are excluded; this is not a claim that photometry
    of saturated targets is recovered. Extended bleed trails may need a supplied
    ``base_mask``. Missing and zero-valued pixels are always excluded.
    """
    flux = np.asarray(flux)
    if flux.ndim != 2:
        raise ValueError("flux must be a two-dimensional image")
    mask = ~np.isfinite(flux) | (flux == 0)
    if base_mask is not None:
        base_mask = np.asarray(base_mask, dtype=bool)
        if base_mask.shape != flux.shape:
            raise ValueError("base_mask must have the same shape as flux")
        mask |= base_mask
    if int(saturation_dilation) != saturation_dilation or saturation_dilation < 0:
        raise ValueError("saturation_dilation must be a nonnegative integer")
    if saturation_limit is not None:
        if not np.isfinite(saturation_limit) or saturation_limit <= 0:
            raise ValueError("saturation_limit must be positive and finite, or None")
        mask |= _dilated_saturation(flux, saturation_limit, saturation_dilation)
    return mask


def _dilated_saturation(flux, saturation_limit, saturation_dilation):
    """Pixels at or above ``saturation_limit`` (e-/s), dilated by whole pixels."""
    saturated = np.isfinite(flux) & (flux >= saturation_limit)
    if saturation_dilation:
        saturated = binary_dilation(saturated, iterations=int(saturation_dilation))
    return saturated


def _source_pixel_mask(source, time, saturation_limit, saturation_dilation, extra_pixel_mask=None):
    base = np.ma.getmaskarray(source.mask)
    if base.shape != source.flux[time].shape:
        base = np.zeros(source.flux[time].shape, dtype=bool)
    supplied = getattr(source, "pixel_mask", None)
    if supplied is not None:
        supplied = np.asarray(supplied, dtype=bool)
        if supplied.shape == source.flux.shape:
            supplied = supplied[time]
        if supplied.shape != base.shape:
            raise ValueError("source.pixel_mask must match an image or the flux cube")
        base = base | supplied
    if extra_pixel_mask is not None:
        extra = np.asarray(extra_pixel_mask, dtype=bool)
        if extra.shape != base.shape:
            raise ValueError("extra_pixel_mask must match the image shape")
        base = base | extra
    return build_pixel_mask(source.flux[time], base, saturation_limit, saturation_dilation)


def _fit_linear_model(matrix, values):
    """Solve finite, full-rank systems without squaring their condition number."""
    matrix, values = np.asarray(matrix), np.asarray(values)
    failed = np.full(matrix.shape[1], np.nan)
    valid = np.isfinite(values) & np.isfinite(matrix).all(axis=1)
    if np.count_nonzero(valid) < matrix.shape[1]:
        return failed
    try:
        fit, _, rank, _ = lstsq(
            matrix[valid], values[valid], lapack_driver="gelsy", check_finite=False
        )
    except (ValueError, np.linalg.LinAlgError):
        return failed
    return fit if rank == matrix.shape[1] and np.isfinite(fit).all() else failed


def _psf_axis_samples(pixels, position, factor, over_size):
    """Sample the centered ePSF at detector-pixel minus actual star position."""
    coordinates = (pixels - position) * factor + over_size // 2
    nodes = np.floor(coordinates).astype(int)
    # At the last grid node use the interval to its left with weight one.
    # All detector pixels have the same subpixel phase, so shift the entire
    # sequence together and retain the historical four-weights star_info API.
    if len(nodes) and np.max(nodes) == over_size - 1:
        nodes -= 1
    fraction = coordinates[0] - nodes[0] if len(nodes) else 0.0
    if len(nodes) and (np.min(nodes) < 0 or np.max(nodes) >= over_size - 1):
        raise ValueError("Detector samples fall outside the supported PSF grid")
    return nodes, fraction


def _target_psf_model(source, star_num, e_psf, factor, psf_size):
    """Evaluate a target over its full support, including pixels outside the cutout."""
    over_size = psf_size * factor + 1
    x = float(source.gaia[f"sector_{source.sector}_x"][star_num])
    y = float(source.gaia[f"sector_{source.sector}_y"][star_num])
    offsets = np.arange(psf_size) - psf_size // 2
    ix, dx = _psf_axis_samples(offsets + round(x), x, factor, over_size)
    iy, dy = _psf_axis_samples(offsets + round(y), y, factor, over_size)
    nodes = (ix[None, :] + over_size * iy[:, None]).flatten()
    indices = np.stack((nodes, nodes + 1, nodes + over_size, nodes + over_size + 1), axis=1)
    weights = bilinear(dx, dy) * source.gaia["tess_flux_ratio"][star_num]
    return (e_psf[:, indices] @ weights).reshape(len(e_psf), psf_size, psf_size)


def _aperture_portion(psf_shape, source_size, x, y):
    """Fraction in the available central 3x3, relative to complete PSF support."""
    half = psf_shape.shape[1] // 2
    valid = np.isfinite(psf_shape).all(axis=(1, 2))
    model = psf_shape[valid]
    denominator = np.sum(model)
    if not model.size or not np.isfinite(denominator) or denominator <= 0:
        return np.nan
    left, right = max(half - 1, half - int(x)), min(half + 2, half + source_size - int(x))
    down, up = max(half - 1, half - int(y)), min(half + 2, half + source_size - int(y))
    return np.sum(model[:, down:up, left:right]) / denominator


def bilinear(x, y, repeat=1):
    """
    A bilinear formula
    np.array([1 - x - y + x * y, x - x * y, y - x * y, x * y] * repeat)
    b, d = array[1]
    a, c = array[0]
    :param x: x
    :param y: y
    :param repeat: side length of epsf
    :return: bilinear interpolation
    """
    return np.array([1 - x - y + x * y, x - x * y, y - x * y, x * y] * repeat)


def get_psf(source, factor=2, psf_size=11, edge_compression=1e-4, c=np.array([0, 0, 0])):
    """
    Generate matrix for PSF fitting
    :param source: tglc.ffi_cut.Source or tglc.ffi_cut.Source_cut, required
    Source or Source_cut object
    :param factor: int, optional
    effective PSF oversampling factor
    :param psf_size: int, optional
    effective PSF side length
    :param edge_compression: float, optional
    parameter for edge compression
    :param c: np.ndarray, optional
    manual modification of Gaia positions in the format of [x, y, theta]
    :return: A, star_info, over_size, x_round, y_round
    A: 2d matrix for least_square
    star_info: star parameters
    over_size: size of oversampled grid of ePSF
    x_round: star horizontal pixel coordinates rounded
    y_round: star vertical pixel coordinates rounded
    """
    if factor <= 0 or int(factor) != factor or factor % 2 != 0:
        raise ValueError("Factor must be a positive even integer.")
    if psf_size <= 0 or int(psf_size) != psf_size or psf_size % 2 != 1:
        raise ValueError("psf_size must be a positive odd integer.")
    half_size = int((psf_size - 1) / 2)
    over_size = psf_size * factor + 1
    size = source.size  # TODO: must be even?
    flux_ratio = np.array(source.gaia["tess_flux_ratio"])

    x_shift = np.array(source.gaia[f"sector_{source.sector}_x"])
    y_shift = np.array(source.gaia[f"sector_{source.sector}_y"])

    x_round = np.round(x_shift).astype(int)
    y_round = np.round(y_shift).astype(int)

    left = np.clip(x_round - half_size, 0, size)
    right = np.clip(x_round + half_size + 1, 0, size)
    down = np.clip(y_round - half_size, 0, size)
    up = np.clip(y_round + half_size + 1, 0, size)

    x_p = np.arange(size)
    y_p = np.arange(size)
    coord = np.arange(size**2).reshape(size, size)
    xx, yy = np.meshgrid((np.arange(size) - (size - 1) / 2), (np.arange(size) - (size - 1) / 2))

    if isinstance(source, Source):
        bg_dof = 6
        A = np.zeros((size**2, over_size**2 + bg_dof))
        A[:, -1] = np.ones(size**2)
        A[:, -2] = yy.flatten()
        A[:, -3] = xx.flatten()
        A[:, -4] = source.mask.data.flatten()
        A[:, -5] = (source.mask.data * xx).flatten()
        A[:, -6] = (source.mask.data * yy).flatten()
    else:
        bg_dof = 3
        A = np.zeros((size**2, over_size**2 + bg_dof))
        A[:, -1] = np.ones(size**2)
        A[:, -2] = yy.flatten()
        A[:, -3] = xx.flatten()
    star_info = []
    for i in range(len(source.gaia)):
        x_psf, x_residual = _psf_axis_samples(
            x_p[left[i] : right[i]], x_shift[i], factor, over_size
        )
        y_psf, y_residual = _psf_axis_samples(y_p[down[i] : up[i]], y_shift[i], factor, over_size)
        x_psf, y_psf = np.meshgrid(x_psf, y_psf)  # super slow here
        a = np.array(x_psf + y_psf * over_size, dtype=np.int64).flatten()
        index = coord[down[i] : up[i], left[i] : right[i]]
        A[
            np.repeat(index, 4),
            np.array([a, a + 1, a + over_size, a + over_size + 1]).flatten(order="F"),
        ] += flux_ratio[i] * bilinear(x_residual, y_residual, repeat=len(a))
        star_info.append((index, a, flux_ratio[i] * bilinear(x_residual, y_residual)))
    coord_ = np.arange(over_size) - over_size // 2
    x_coord, y_coord = np.meshgrid(coord_, coord_)
    variance = psf_size
    dist = (1 - np.exp(-0.5 * (x_coord**4 + y_coord**4) / variance**4)) * edge_compression  # 1e-3
    A_mod = np.diag(dist.flatten())
    A_mod = np.concatenate((A_mod, (np.zeros((over_size**2, bg_dof)))), axis=-1)
    A = np.append(A, A_mod, axis=0)
    return A, star_info, over_size, x_round, y_round


def fit_psf(
    A,
    source,
    over_size,
    power=0.8,
    time=0,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
    extra_pixel_mask=None,
):
    """
    Fit the ePSF with weighted, rank-revealing least squares.

    Saturation thresholds are in e-/s. Persistent masks, per-cadence saturation,
    nonfinite pixels, and zero-weight pixels are excluded. An underdetermined or
    numerically failed fit returns NaN parameters rather than plausible values.
    :param A: np.ndarray, required
    2d matrix for least_square
    :param source: tglc.ffi_cut.Source or tglc.ffi_cut.Source_cut, required
    Source or Source_cut object
    :param over_size: int, required
    size of oversampled grid of ePSF
    :param power: float, optional
    power for weighting bright stars' contribution to the fit. 1 means same contribution from all stars,
    <1 means emphasizing dimmer stars
    :param time: int, required
    time index of this ePSF fit
    :param saturation_limit: float or None, optional
    Pixel saturation threshold in e-/s; None disables the brightness threshold.
    :param saturation_dilation: int, optional
    Number of adjacent-pixel dilation iterations around saturated pixels.
    :param extra_pixel_mask: array, optional
    Additional two-dimensional mask, with True indicating excluded pixels.
    :return: fit result
    """
    saturated_index = _source_pixel_mask(
        source, time, saturation_limit, saturation_dilation, extra_pixel_mask
    ).flatten()
    flux = source.flux[time].flatten()
    usable = ~saturated_index
    if not np.any(usable):
        return np.full(A.shape[1], np.nan)
    saturated_index |= flux < 0.8 * np.median(flux[usable])

    b = np.delete(flux, saturated_index)
    scaler = np.abs(np.delete(flux, saturated_index)) ** power
    b = np.append(b, np.zeros(over_size**2))
    scaler = np.append(scaler, np.ones(over_size**2))

    a = np.delete(A, np.where(saturated_index), 0) / scaler[:, np.newaxis]
    b = b / scaler
    return _fit_linear_model(a, b)


def fit_lc(
    A,
    source,
    star_info=None,
    x=0.0,
    y=0.0,
    star_num=0,
    factor=2,
    psf_size=11,
    e_psf=None,
    near_edge=False,
    prior=None,
    x_all=None,
    y_all=None,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
    extra_pixel_mask=None,
):
    """
    Produce matrix for least_square fitting without a certain target
    :param A: np.ndarray, required
    2d matrix for least_square
    :param source: tglc.ffi_cut.Source or tglc.ffi_cut.Source_cut, required
    Source or Source_cut object
    :param star_info: np.ndarray, required
    star parameters
    :param x: float, required
    target horizontal pixel coordinate
    :param y: float, required
    target vertical pixel coordinate
    :param star_num: int, required
    target star index
    :param factor: int, optional
    effective PSF oversampling factor
    :param psf_size: int, optional
    effective PSF side length
    :param e_psf: np.ndarray, required
    effective PSF as a 3d array as a timeseries
    :param near_edge: boolean, required
    whether the star is 2 pixels or closer to the edge of a CCD
    :return: aperture lightcurve, PSF lightcurve, vertical pixel coord, horizontal pixel coord, portion of light in aperture
    """
    if prior is not None and (x_all is None or y_all is None):
        raise ValueError("The field-star prior requires x_all and y_all.")
    prior = _validate_prior(prior)
    x, y = int(x), int(y)
    if psf_size < 5:
        raise ValueError("Target extraction requires a PSF at least 5 pixels across.")
    over_size = psf_size * factor + 1
    a = star_info[star_num][1]
    star_info_num = (
        np.repeat(star_info[star_num][0], 4),
        np.array([a, a + 1, a + over_size, a + over_size + 1]).flatten(order="F"),
        np.tile(star_info[star_num][2], len(a)),
    )
    size = source.size  # TODO: must be even?
    cut_size = 5
    left, right = max(0, int(x) - cut_size // 2), min(size, int(x) + cut_size // 2 + 1)
    down, up = max(0, int(y) - cut_size // 2), min(size, int(y) + cut_size // 2 + 1)
    near_edge = near_edge or right - left != cut_size or up - down != cut_size
    coord = np.arange(size**2).reshape(size, size)
    index = np.array(coord[down:up, left:right]).flatten()
    A_cut = np.zeros((len(index), np.shape(A)[1]))
    A_target = np.zeros((len(index), np.shape(A)[1]))
    for i in range(len(index)):
        A_ = np.zeros(A.shape[1])
        star_pos = np.where(star_info_num[0] == index[i])[0]
        A_[star_info_num[1][star_pos]] = star_info_num[2][star_pos]
        A_target[i] = A_
        A_cut[i] = A[index[i], :] - A_
    aperture = np.zeros((len(source.time), len(index)))
    for j in range(len(source.time)):
        aperture[j] = np.array(source.flux[j][down:up, left:right]).flatten() - np.dot(
            A_cut, e_psf[j]
        )
    aperture = aperture.reshape((len(source.time), up - down, right - left))
    h = up - down
    w = right - left
    valid_epsf = e_psf[np.isfinite(e_psf).all(axis=1)]
    median_epsf = (
        np.median(valid_epsf, axis=0) if len(valid_epsf) else np.full(e_psf.shape[1], np.nan)
    )
    target_plane = (A_target @ median_epsf).reshape(h, w)
    field_plane = (A_cut @ median_epsf).reshape(h, w)
    target_5x5 = np.full((cut_size, cut_size), np.nan)
    field_stars_5x5 = np.full((cut_size, cut_size), np.nan)
    y0 = int(down - y + cut_size // 2)
    x0 = int(left - x + cut_size // 2)
    target_5x5[y0 : y0 + h, x0 : x0 + w] = target_plane
    field_stars_5x5[y0 : y0 + h, x0 : x0 + w] = field_plane

    if prior is not None and not near_edge and valid_epsf.size:
        psf_lc = _fit_field_amplitudes(
            source,
            x_all,
            y_all,
            star_num,
            factor,
            psf_size,
            e_psf,
            aperture,
            left,
            right,
            down,
            up,
            prior,
            saturation_limit,
            saturation_dilation,
            extra_pixel_mask,
        )
        portion = _aperture_portion(
            _target_psf_model(source, star_num, e_psf, factor, psf_size), size, x, y
        )
        return aperture, psf_lc, y - down, x - left, portion, target_5x5, field_stars_5x5

    psf_shape = _target_psf_model(source, star_num, e_psf, factor, psf_size)
    portion = _aperture_portion(psf_shape, size, x, y)
    if near_edge or not valid_epsf.size:
        psf_lc = np.full(len(source.time), np.nan)
        return aperture, psf_lc, y - down, x - left, portion, target_5x5, field_stars_5x5
    left_ = left - x + psf_size // 2
    right_ = right - x + psf_size // 2
    down_ = down - y + psf_size // 2
    up_ = up - y + psf_size // 2
    psf_sim = psf_shape[:, down_:up_, left_:right_]

    psf_lc = np.zeros(len(source.time))
    A_ = np.zeros((cut_size**2, 4))
    xx, yy = np.meshgrid(
        (np.arange(cut_size) - (cut_size - 1) / 2), (np.arange(cut_size) - (cut_size - 1) / 2)
    )
    A_[:, -1] = np.ones(cut_size**2)
    A_[:, -2] = yy.flatten()
    A_[:, -3] = xx.flatten()
    edge_pixel = np.array([0, 1, 2, 3, 4, 5, 9, 10, 14, 15, 19, 20, 21, 22, 23, 24])
    med_aperture = np.ma.median(np.ma.masked_invalid(aperture), axis=0).filled(np.nan).flatten()
    edge_flux = med_aperture[edge_pixel]
    finite_edge = edge_flux[np.isfinite(edge_flux)]
    outliers = np.zeros(len(edge_pixel), dtype=bool)
    if finite_edge.size:
        outliers = np.abs(edge_flux - np.median(finite_edge)) > np.std(finite_edge)
    epsf_sum = np.sum(np.nanmedian(psf_shape, axis=0))
    if not np.isfinite(epsf_sum) or epsf_sum == 0:
        psf_lc.fill(np.nan)
        return aperture, psf_lc, y - down, x - left, portion, target_5x5, field_stars_5x5
    for j in range(len(source.time)):
        if np.isnan(psf_sim[j, :, :]).any():
            psf_lc[j] = np.nan
        else:
            aper_flat = aperture[j, :, :].flatten()
            A_[:, 0] = psf_sim[j, :, :].flatten() / epsf_sum
            bad = _source_pixel_mask(
                source, j, saturation_limit, saturation_dilation, extra_pixel_mask
            )[down:up, left:right].flatten()
            bad[edge_pixel[outliers]] = True
            psf_lc[j] = _fit_linear_model(A_[~bad], aper_flat[~bad])[0]
    return aperture, psf_lc, y - down, x - left, portion, target_5x5, field_stars_5x5


def fit_lc_float_field(
    A,
    source,
    star_info=None,
    x=np.array([]),
    y=np.array([]),
    star_num=0,
    factor=2,
    psf_size=11,
    e_psf=None,
    near_edge=False,
    prior=0.001,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
    extra_pixel_mask=None,
):
    """Extract aperture and PSF fluxes with a Gaussian prior for nearby stars."""
    return fit_lc(
        A,
        source,
        star_info=star_info,
        x=x[star_num],
        y=y[star_num],
        star_num=star_num,
        factor=factor,
        psf_size=psf_size,
        e_psf=e_psf,
        near_edge=near_edge,
        prior=prior,
        x_all=x,
        y_all=y,
        saturation_limit=saturation_limit,
        saturation_dilation=saturation_dilation,
        extra_pixel_mask=extra_pixel_mask,
    )[:5]


def _fit_field_amplitudes(
    source,
    x,
    y,
    star_num,
    factor,
    psf_size,
    e_psf,
    aperture,
    left,
    right,
    down,
    up,
    prior,
    saturation_limit,
    saturation_dilation,
    extra_pixel_mask,
):
    field_star_num = []
    for j in range(len(source.gaia)):
        if np.abs(x[j] - x[star_num]) < 5 and np.abs(y[j] - y[star_num]) < 5:
            field_star_num.append(j)

    cut_size = 5
    psf_lc = np.zeros(len(source.time))
    A_ = np.zeros((cut_size**2 + len(field_star_num), len(field_star_num) + 3))
    xx, yy = np.meshgrid(
        (np.arange(cut_size) - (cut_size - 1) / 2), (np.arange(cut_size) - (cut_size - 1) / 2)
    )
    A_[: (cut_size**2), -1] = np.ones(cut_size**2)
    A_[: (cut_size**2), -2] = yy.flatten()
    A_[: (cut_size**2), -3] = xx.flatten()
    psf_sim = np.zeros((len(source.time), psf_size**2 + len(field_star_num), len(field_star_num)))
    coord = np.arange(psf_size**2).reshape(psf_size, psf_size)
    center = psf_size // 2
    window_indices = coord[
        center - cut_size // 2 : center + cut_size // 2 + 1,
        center - cut_size // 2 : center + cut_size // 2 + 1,
    ]
    for j, star in enumerate(field_star_num):
        delta_x = x[star_num] - x[star]
        delta_y = y[star_num] - y[star]
        left_shift = np.maximum(delta_x, 0)
        right_shift = np.minimum(psf_size + delta_x, psf_size)
        down_shift = np.maximum(delta_y, 0)
        up_shift = np.minimum(psf_size + delta_y, psf_size)
        left_shift_ = np.maximum(-delta_x, 0)
        right_shift_ = np.minimum(psf_size - delta_x, psf_size)
        down_shift_ = np.maximum(-delta_y, 0)
        up_shift_ = np.minimum(psf_size - delta_y, psf_size)

        psf_shape = _target_psf_model(source, star, e_psf, factor, psf_size)
        epsf_sum = np.sum(np.nanmedian(psf_shape, axis=0))
        if not np.isfinite(epsf_sum) or epsf_sum == 0:
            return np.full(len(source.time), np.nan)
        psf_sim_index = coord[down_shift:up_shift, left_shift:right_shift].flatten()
        psf_sim[:, psf_sim_index, j] = (
            psf_shape[:, down_shift_:up_shift_, left_shift_:right_shift_].reshape(
                len(source.time), -1
            )
            / epsf_sum
        )
        if star != star_num:
            psf_sim[:, psf_size**2 + j, j] = np.ones(len(source.time)) / (
                prior * 1.5e4 * 10 ** ((10 - source.gaia[star]["tess_mag"]) / 2.5)
            )

    star_index = field_star_num.index(star_num)
    for j in range(len(source.time)):
        if np.isnan(psf_sim[j, :, :]).any():
            psf_lc[j] = np.nan
        else:
            aper_flat = aperture[j, :, :].flatten()
            aper_flat = np.append(aper_flat, np.zeros(len(field_star_num) - 1))  # / prior
            postcards = psf_sim[j, window_indices, :].reshape(cut_size**2, len(field_star_num))
            A_[: cut_size**2, : len(field_star_num)] = postcards
            A_[cut_size**2 :, : len(field_star_num)] = psf_sim[j, psf_size**2 :, :].reshape(
                len(field_star_num), len(field_star_num)
            )
            a = np.delete(A_, cut_size**2 + star_index, 0)
            bad = _source_pixel_mask(
                source, j, saturation_limit, saturation_dilation, extra_pixel_mask
            )[down:up, left:right].flatten()
            bad = np.append(bad, np.zeros(len(field_star_num) - 1, dtype=bool))
            psf_lc[j] = _fit_linear_model(a[~bad], aper_flat[~bad])[star_index]
    return psf_lc


def _detrend_flux(time, flux):
    finite = np.isfinite(flux) & np.isfinite(time)
    if np.count_nonzero(finite) < 3:
        return np.full(len(flux), np.nan)
    median = np.median(flux[finite])
    if median == 0:
        return np.full(len(flux), np.nan)
    normalized = flux / median
    # Keep the legacy detrending guard without censoring the signed flux product.
    normalized[(normalized > 100) | ~finite] = np.nan
    usable = np.isfinite(normalized)
    if np.count_nonzero(usable) < 3:
        return np.full(len(flux), np.nan)
    shifted = normalized - np.min(normalized[usable]) + 1000
    _, trend = flatten(time, shifted, window_length=1, method="biweight", return_trend=True)
    return (shifted - trend) / np.median(normalized[usable]) + 1


def bg_mod(
    source,
    q=None,
    aper_lc=None,
    psf_lc=None,
    portion=None,
    star_num=0,
    near_edge=False,
    return_offsets=False,
):
    """
    background modification
    :param source: tglc.ffi_cut.Source or tglc.ffi_cut.Source_cut, required
    Source or Source_cut object
    :param q: list, optional
    list of booleans that filter the data points
    :param aper_lc: np.ndarray, required
    aperture light curve
    :param psf_lc: np.ndarray, required
    PSF light curve
    :param portion: float, required
    portion of light in aperture
    :param star_num: int, required,
    star index
    :param near_edge: boolean, required
    whether the star is 2 pixels or closer to the edge of a CCD
    :param return_offsets: boolean, optional
    Return (aperture offset, PSF offset) as the first item. The historical default
    returns just the PSF offset. Linear flux retains negative values; an empty
    valid reference set produces a missing offset and missing normalized flux.
    :return: local background, modified aperture light curve, modified PSF light curve
    """
    bar = 15000 * 10 ** ((source.gaia["tess_mag"][star_num] - 10) / -2.5)
    aperture_bar = bar * portion
    if q is None:
        q = slice(None)
    aper_reference = np.asarray(aper_lc)[q]
    aper_reference = aper_reference[np.isfinite(aper_reference)]
    aper_bg = np.median(aper_reference) - aperture_bar if aper_reference.size else np.nan
    aper_lc = np.asarray(aper_lc, dtype=float) - aper_bg
    psf_bar = bar
    psf_reference = np.asarray(psf_lc)[q]
    psf_reference = psf_reference[np.isfinite(psf_reference)]
    psf_bg = np.median(psf_reference) - psf_bar if psf_reference.size else np.nan
    psf_lc = np.asarray(psf_lc, dtype=float) - psf_bg
    local_bg = (aper_bg, psf_bg) if return_offsets else psf_bg
    cal_aper_lc = _detrend_flux(source.time, aper_lc)
    cal_psf_lc = psf_lc.copy() if near_edge else _detrend_flux(source.time, psf_lc)
    return local_bg, aper_lc, psf_lc, cal_aper_lc, cal_psf_lc


def _fit_epsf_series(
    A,
    source,
    over_size,
    bg_dof,
    power=DEFAULT_FIT_POWER,
    no_progress_bar=False,
    cancel_check=None,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
):
    """Fit the effective PSF at every cadence.

    Shows a tqdm status bar in interactive terminals and additionally emits
    a loguru progress line every ~5% of cadences, so progress stays visible
    when stdout is captured to a log file (e.g. the web GUI job log) where
    the tqdm bar does not render.

    If ``cancel_check`` is provided and returns truthy at any cadence, the
    loop aborts immediately with ``InterruptedError`` so an external
    cancellation (e.g. the web GUI's Cancel button) actually stops the
    compute instead of waiting for it to finish naturally.
    """
    ntime = len(source.time)
    e_psf = np.full((ntime, over_size**2 + bg_dof), np.nan)
    log_every = max(1, ntime // 20)
    for i in trange(ntime, desc="Fitting ePSF", disable=no_progress_bar):
        if cancel_check is not None and cancel_check():
            raise InterruptedError(f"ePSF fitting cancelled at cadence {i}/{ntime}")
        if np.isfinite(source.time[i]):
            e_psf[i] = fit_psf(
                A,
                source,
                over_size,
                power=power,
                time=i,
                saturation_limit=saturation_limit,
                saturation_dilation=saturation_dilation,
            )
        done = i + 1
        if not no_progress_bar and (done % log_every == 0 or done == ntime):
            logger.info(f"ePSF fitting: {done}/{ntime} ({100 * done // ntime}%)")
    return e_psf


def _get_epsf(
    A,
    source,
    over_size,
    config,
    cache_dir,
    target,
    no_progress_bar=False,
    cancel_check=None,
):
    bg_dof = A.shape[1] - over_size**2
    fingerprint = None
    if cache_dir is not None:
        fingerprint = epsf_fingerprint(source, A, config)
        prefix = f"epsf_{target}_s{source.sector}_size{source.size}"
        cache_path = Path(cache_dir) / f"{prefix}_{fingerprint[:16]}.npz"
        cached = load_epsf_cache(cache_path, fingerprint, (len(source.time), A.shape[1]))
        if cached is not None:
            if not no_progress_bar:
                logger.info(f"Loaded TGLC ePSF from {cache_path}")
            return cached, fingerprint

    e_psf = _fit_epsf_series(
        A,
        source,
        over_size,
        bg_dof,
        power=config["power"],
        no_progress_bar=no_progress_bar,
        cancel_check=cancel_check,
        saturation_limit=config["saturation_limit"],
        saturation_dilation=config["saturation_dilation"],
    )
    if fingerprint is not None:
        try:
            save_epsf_cache(cache_path, e_psf, fingerprint, config)
        except OSError as exc:
            logger.warning(f"Could not cache ePSF ({exc}).")
        else:
            prune_epsf_cache(cache_path.parent, prefix, keep=cache_path)
    return e_psf, fingerprint


def prune_epsf_cache(directory, prefix, keep):
    """Remove other fits of one target, sector and cutout size, and its legacy file.

    Each fingerprint gets its own file, so without pruning every change of input
    or settings would leave the previous fit behind. Only exact
    ``<prefix>_<16 hex>.npz`` names and the pre-0.8.1 ``<prefix>.npy`` are removed.
    """
    stale = re.compile(re.escape(prefix) + r"(_[0-9a-f]{16}\.npz|\.npy)")
    for path in Path(directory).iterdir():
        if path != keep and stale.fullmatch(path.name):
            try:
                path.unlink()
            except OSError as exc:
                logger.warning(f"Could not remove stale ePSF cache {path} ({exc}).")


def _fit_config(psf_size, factor, edge_compression, power, saturation_limit, saturation_dilation):
    if saturation_limit is not None:
        saturation_limit = float(saturation_limit)
        if not np.isfinite(saturation_limit) or saturation_limit <= 0:
            raise ValueError("saturation_limit must be positive and finite, or None")
    if (
        not np.isfinite(saturation_dilation)
        or int(saturation_dilation) != saturation_dilation
        or saturation_dilation < 0
    ):
        raise ValueError("saturation_dilation must be a nonnegative integer")
    return {
        "ffi": "SPOC",
        "psf_size": psf_size,
        "factor": factor,
        "edge_compression": edge_compression,
        "power": power,
        "saturation_limit": saturation_limit,
        "saturation_dilation": int(saturation_dilation),
    }


def _cadence_quality(source, e_psf):
    flags = np.zeros(len(source.time), dtype=np.int32)
    flags[background_outliers(e_psf[:, -1])] |= HIGH_BACKGROUND
    flags[~np.isfinite(e_psf).all(axis=1) | ~np.isfinite(source.time)] |= EPSF_FAILED
    good = (np.asarray(source.quality) == 0) & (flags == 0)
    if not good.any():
        flags |= NO_GOOD_REFERENCE
    return flags, good


def _image_bounds(source, cut_x=0, cut_y=0):
    if isinstance(source, Source):
        return (
            1.5 if cut_x != 0 else -0.5,
            source.size - (2.5 if cut_x != 13 else 0.5),
            1.5 if cut_y != 0 else -0.5,
            source.size - (2.5 if cut_y != 13 else 0.5),
        )
    y, x = np.where(np.any(np.isfinite(source.flux), axis=0))
    if not x.size:
        raise ValueError("No finite pixels in this TGLC cutout.")
    return x.min() - 0.5, x.max() + 0.5, y.min() - 0.5, y.max() + 0.5


@dataclass
class _TargetPhotometry:
    aperture: np.ndarray
    aperture_flux: np.ndarray
    psf_flux: np.ndarray
    cal_aperture_flux: np.ndarray
    cal_psf_flux: np.ndarray
    raw_aperture_flux: np.ndarray
    raw_psf_flux: np.ndarray
    portion: float
    background: np.ndarray
    offsets: tuple
    flags: np.ndarray
    target_image: np.ndarray
    field_image: np.ndarray

    @property
    def contamination(self):
        return _contamination(self.target_image, self.field_image)


def _contamination(target, field):
    target_flux = np.nansum(target[1:4, 1:4])
    if not np.isfinite(target_flux) or target_flux <= 0:
        return np.nan
    return float(np.nansum(field[1:4, 1:4]) / target_flux)


def _fits_number(value):
    return value if value is not None and np.isfinite(value) else "NaN"


def _correct_aperture(flux, portion):
    return flux / portion if np.isfinite(portion) and portion > 0 else np.full(len(flux), np.nan)


def _mad_scatter(flux):
    finite = flux[np.isfinite(flux)]
    return 1.4826 * np.median(np.abs(finite - np.median(finite))) if finite.size else np.nan


def _aperture_pixel_state(source, x, y, saturation_limit, saturation_dilation):
    """Per cadence: (any excluded pixel, any saturated pixel) in the 3x3 aperture.

    ``SATURATED`` describes the aperture that the aperture flux is summed over,
    not a wider box: a saturated neighbour outside it leaves both products usable.
    """
    box = (slice(max(0, y - 1), y + 2), slice(max(0, x - 1), x + 2))
    ntime = len(source.flux)
    masked = np.zeros(ntime, dtype=bool)
    saturated = np.zeros(ntime, dtype=bool)
    for j, frame in enumerate(source.flux):
        mask = _source_pixel_mask(source, j, saturation_limit, saturation_dilation)
        masked[j] = mask[box].any()
        if saturation_limit is not None:
            hot = _dilated_saturation(frame, saturation_limit, saturation_dilation)
            saturated[j] = hot[box].any()
    return masked, saturated


def _extract_target(
    A,
    source,
    star_info,
    x_round,
    y_round,
    star_idx,
    e_psf,
    prior,
    near_edge,
    flags,
    good,
    config,
):
    x, y = x_round[star_idx], y_round[star_idx]
    saturation_limit = config["saturation_limit"]
    saturation_dilation = config["saturation_dilation"]
    aperture, psf, star_y, star_x, portion, target, field = fit_lc(
        A,
        source,
        star_info=star_info,
        x=x,
        y=y,
        star_num=star_idx,
        factor=config["factor"],
        psf_size=config["psf_size"],
        e_psf=e_psf,
        near_edge=near_edge,
        prior=prior,
        x_all=x_round,
        y_all=y_round,
        saturation_limit=saturation_limit,
        saturation_dilation=saturation_dilation,
    )
    aper = np.sum(
        aperture[:, max(0, star_y - 1) : star_y + 2, max(0, star_x - 1) : star_x + 2],
        axis=(1, 2),
    )
    masked, saturated = _aperture_pixel_state(source, x, y, saturation_limit, saturation_dilation)
    aper[masked] = np.nan
    flags = flags.copy()
    flags[saturated] |= SATURATED

    raw_aper, raw_psf = aper.copy(), psf.copy()
    offsets, aper, psf, cal_aper, cal_psf = bg_mod(
        source,
        q=good,
        portion=portion,
        psf_lc=psf,
        aper_lc=aper,
        near_edge=near_edge,
        star_num=star_idx,
        return_offsets=True,
    )
    bg_dof = A.shape[1] - (config["psf_size"] * config["factor"] + 1) ** 2
    background = e_psf[:, -bg_dof:] @ A[x + source.size * y, -bg_dof:]
    flags[background_outliers(background, sigma=5)] |= HIGH_BACKGROUND
    flags[~np.isfinite(cal_aper)] |= APERTURE_INVALID
    flags[~np.isfinite(cal_psf)] |= PSF_INVALID
    if not np.isfinite(portion) or portion <= 0:
        flags |= APERTURE_INVALID
    if not np.isfinite(offsets).any():
        flags |= NO_GOOD_REFERENCE

    return _TargetPhotometry(
        aperture,
        aper,
        psf,
        cal_aper,
        cal_psf,
        raw_aper,
        raw_psf,
        portion,
        background,
        offsets,
        flags,
        target,
        field,
    )


def _tic_to_designation(source, tic_id):
    tic = getattr(source, "tic", None)
    if tic is None or "dr3_source_id" not in tic.colnames:
        return None
    tic_rows = tic[tic["TIC"] == tic_id]
    gaia_ids = np.unique(np.ma.asarray(tic_rows["dr3_source_id"]).compressed())
    return f"Gaia DR3 {gaia_ids[0]}" if gaia_ids.size == 1 else None


def _target_matches(source, name):
    """Return Gaia rows for a designation or an unambiguous TIC crossmatch."""
    designations = np.asarray(source.gaia["designation"])
    matches = np.flatnonzero(designations == str(name))
    if matches.size:
        return matches
    normalized = _normalize_tic_target(name)
    if isinstance(normalized, str) and normalized.startswith("TIC "):
        designation = _tic_to_designation(source, int(normalized[4:]))
        if designation is not None:
            return np.flatnonzero(designations == designation)
    return matches


def epsf(
    source,
    psf_size=11,
    factor=2,
    local_directory="",
    target=None,
    cut_x=0,
    cut_y=0,
    sector=0,
    limit_mag=16,
    edge_compression=1e-4,
    power=DEFAULT_FIT_POWER,
    name=None,
    save_aper=False,
    no_progress_bar=False,
    prior=None,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
):
    """Fit TGLC photometry and write FITS light curves for a source."""
    prior = _validate_prior(prior)
    A, star_info, over_size, x_round, y_round = get_psf(
        source,
        psf_size=psf_size,
        factor=factor,
        edge_compression=edge_compression,
    )
    root = Path(local_directory)
    lc_dir, epsf_dir = root / "lc", root / "epsf"
    if isinstance(source, Source):
        detector = f"{source.camera}-{source.ccd}"
        lc_dir, epsf_dir = lc_dir / detector, epsf_dir / detector
    lc_dir.mkdir(parents=True, exist_ok=True)
    target = f"{cut_x:02d}_{cut_y:02d}" if target is None else _cache_label(str(target))
    config = _fit_config(
        psf_size, factor, edge_compression, power, saturation_limit, saturation_dilation
    )
    e_psf, fingerprint = _get_epsf(A, source, over_size, config, epsf_dir, target, no_progress_bar)
    flags, good = _cadence_quality(source, e_psf)
    x_left, x_right, y_left, y_right = _image_bounds(source, cut_x, cut_y)
    targets = np.flatnonzero(np.asarray(source.gaia["tess_mag"]) <= limit_mag)
    if name is not None:
        targets = _target_matches(source, name)
        if targets.size != 1:
            raise ValueError(
                f"Target {name!r} does not have one verified Gaia match in sector {source.sector}."
            )

    for k in trange(len(targets), desc="Fitting lc", disable=no_progress_bar):
        i = targets[k]
        x, y = x_round[i], y_round[i]
        if not (x_left <= x < x_right and y_left <= y < y_right):
            continue
        near_edge = not (x_left + 2 <= x < x_right - 2 and y_left + 2 <= y < y_right - 2)
        result = _extract_target(
            A,
            source,
            star_info,
            x_round,
            y_round,
            i,
            e_psf,
            prior,
            near_edge,
            flags,
            good,
            config,
        )
        lc_output(
            source,
            local_directory=lc_dir,
            index=i,
            tess_flag=source.quality,
            cut_x=cut_x,
            cut_y=cut_y,
            cadence=source.cadence,
            aperture=result.aperture.astype(np.float32),
            star_y=y,
            star_x=x,
            tglc_flag=result.flags,
            bg=result.background,
            time=source.time,
            psf_lc=result.psf_flux,
            cal_psf_lc=result.cal_psf_flux,
            aper_lc=result.aperture_flux,
            cal_aper_lc=result.cal_aperture_flux,
            local_bg=result.offsets[0],
            psf_local_bg=result.offsets[1],
            x_aperture=float(source.gaia[f"sector_{source.sector}_x"][i] - max(0, x - 2)),
            y_aperture=float(source.gaia[f"sector_{source.sector}_y"][i] - max(0, y - 2)),
            near_edge=near_edge,
            save_aper=save_aper,
            portion=result.portion,
            prior=prior,
            transient=getattr(source, "transient", None),
            target_5x5=result.target_image,
            field_stars_5x5=result.field_image,
            raw_aper_lc=result.raw_aperture_flux,
            raw_psf_lc=result.raw_psf_flux,
            fit_fingerprint=fingerprint,
        )


def _point_to_point_scatter(flux):
    """Robust white-noise estimate: MAD of successive flux differences / sqrt(2).

    Unlike a plain MAD of the light curve, the first-difference scatter
    isolates high-frequency (instrumental / photon) noise and is *not*
    inflated by genuine astrophysical variability.  This makes it safe to use
    when picking the less-noisy of two light curves: a plain MAD would
    systematically penalise the light curve of a truly variable star.

    Parameters
    ----------
    flux : np.ndarray
        Light curve flux (NaNs allowed).

    Returns
    -------
    float
        Point-to-point scatter, or ``np.nan`` if there are <3 finite points.
    """
    finite = flux[np.isfinite(flux)]
    if finite.size < 3:
        return np.nan
    diff = np.diff(finite)
    return 1.4826 * np.nanmedian(np.abs(diff - np.nanmedian(diff))) / np.sqrt(2)


def _choose_photometry(
    cal_aper_lc,
    cal_psf_lc,
    near_edge,
    contamination,
    tess_mag,
    contam_high=1.0,
    contam_low=0.05,
    bright_mag=12.0,
    faint_mag=13.0,
    margin=0.05,
):
    """Decide whether the aperture or PSF light curve is the better product.

    The decision is deterministic and applied in priority order:

    1. Hard eliminations -- if the PSF light curve is undefined (target near
       a CCD edge) or has too few valid cadences, aperture is the only option.
    2. Crowding -- a high contamination ratio favours PSF photometry, whose
       explicit forward model decontaminates better than a fixed 3x3 aperture;
       a bright, isolated star favours the simpler aperture photometry.
    3. Precision -- otherwise pick the light curve with the lower
       point-to-point scatter, requiring a margin to avoid noise-driven
       flip-flopping (see :func:`_point_to_point_scatter`).
    4. Soft default -- faint stars favour PSF; otherwise aperture, which is
       the upstream convention (TGLC plotting helpers default to
       ``cal_aper_flux``).

    Returns
    -------
    tuple(str, str, dict)
        ``(choice, reason, metrics)`` where ``choice`` is ``"aperture"`` or
        ``"psf"``, ``reason`` is a human-readable explanation, and ``metrics``
        holds the scalar values behind the decision.
    """
    aper_p2p = _point_to_point_scatter(cal_aper_lc)
    psf_p2p = _point_to_point_scatter(cal_psf_lc)
    aper_valid = int(np.sum(np.isfinite(cal_aper_lc)))
    psf_valid = int(np.sum(np.isfinite(cal_psf_lc)))
    metrics = {
        "APER_P2P": aper_p2p,
        "PSF_P2P": psf_p2p,
        "APER_NVALID": aper_valid,
        "PSF_NVALID": psf_valid,
        "CONTAMRT": contamination,
    }

    if aper_valid == 0 and psf_valid > 0:
        return "psf", "aperture light curve has no valid cadences", metrics
    if near_edge:
        return "aperture", "near edge: PSF light curve is undefined", metrics
    if psf_valid == 0 or not np.isfinite(psf_p2p):
        return "aperture", "PSF light curve has no valid cadences", metrics
    if aper_valid > 0 and psf_valid < 0.5 * aper_valid:
        return (
            "aperture",
            f"PSF has too few valid cadences ({psf_valid} < 50% of {aper_valid})",
            metrics,
        )

    # 2. Crowding: explicit forward model decontaminates better.
    if np.isfinite(contamination) and contamination >= contam_high:
        return (
            "psf",
            f"high contamination ({contamination:.3f} >= {contam_high})",
            metrics,
        )
    if (
        np.isfinite(contamination)
        and contamination <= contam_low
        and np.isfinite(tess_mag)
        and tess_mag <= bright_mag
    ):
        return (
            "aperture",
            f"bright (T={tess_mag:.1f}) and isolated "
            f"(contamination {contamination:.3f} <= {contam_low})",
            metrics,
        )

    # 3. Precision tie-break on point-to-point scatter.
    if np.isfinite(aper_p2p) and np.isfinite(psf_p2p):
        if psf_p2p < aper_p2p * (1.0 - margin):
            return (
                "psf",
                f"lower point-to-point scatter (PSF {psf_p2p:.5f} < aperture {aper_p2p:.5f})",
                metrics,
            )
        if aper_p2p < psf_p2p * (1.0 - margin):
            return (
                "aperture",
                f"lower point-to-point scatter (aperture {aper_p2p:.5f} < PSF {psf_p2p:.5f})",
                metrics,
            )

    # 4. Soft default: faint stars favour PSF; otherwise aperture.
    if np.isfinite(tess_mag) and tess_mag >= faint_mag:
        return "psf", f"faint star (T={tess_mag:.1f}); metrics within margin", metrics
    return "aperture", "default (aperture, upstream convention)", metrics


def tglc_quality_mask(lc, quality_bitmask="default"):
    """Boolean mask of good cadences for a light curve from :func:`get_tglc_lc`.

    A cadence must pass the requested TESS bitmask and have no TGLC flags
    affecting the selected photometry. ``quality_bitmask="none"`` keeps every cadence.
    """
    from lightkurve.utils import TessQualityFlags

    n = len(lc)
    if isinstance(quality_bitmask, str) and quality_bitmask.lower() == "none":
        return np.ones(n, dtype=bool)
    if "tess_flags" not in lc.colnames or "tglc_flags" not in lc.colnames:
        logger.warning("Light curve has no TGLC quality columns; keeping all cadences.")
        return np.ones(n, dtype=bool)
    # int32 avoids lightkurve's int16 overflow with the 'hardest' bitmask.
    tess_flags = np.asarray(lc["tess_flags"]).astype(np.int32)
    good = TessQualityFlags.create_quality_mask(tess_flags, bitmask=quality_bitmask)
    flags = np.asarray(lc["tglc_flags"], dtype=np.int32)
    # A cadence can have usable aperture photometry when the PSF fit is missing,
    # and vice versa. Quicklook may switch flux products before applying this mask.
    # The PSF fit already excludes saturated pixels, so a saturated aperture does
    # not invalidate PSF photometry (bright stars such as pi Men keep their PSF
    # light curve).
    if lc.meta.get("PROCVER") == PROCESSING_VERSION:
        flux_origin = lc.meta.get("FLUX_ORIGIN")
        if flux_origin == "cal_aper_flux":
            flags = flags & ~PSF_INVALID
        elif flux_origin == "cal_psf_flux":
            flags = flags & ~(APERTURE_INVALID | SATURATED)
    return good & (flags == 0)


def _has_target_coords(source):
    """True if ``source`` records where the requested target is on the sky."""
    return (
        getattr(source, "target_ra", None) is not None
        and getattr(source, "target_dec", None) is not None
    )


def find_target_index(source):
    """Return the row of ``source.gaia`` that is the requested target.

    Prefer a verified TIC-to-Gaia DR3 match. When a crossmatch is unavailable,
    use the position resolved by ``Source_cut``. Sources without a target
    position use the star nearest the TESScut centre.
    """
    gaia = source.gaia
    if len(gaia) == 0:
        raise ValueError("No Gaia stars in the cutout; cannot identify the target.")
    target_ra = getattr(source, "target_ra", None)
    target_dec = getattr(source, "target_dec", None)
    target_tic = getattr(source, "target_tic", None)
    if target_tic is not None:
        designation = _tic_to_designation(source, target_tic)
        if designation is not None:
            matches = np.flatnonzero(np.asarray(gaia["designation"]) == designation)
            if matches.size != 1:
                raise ValueError(
                    f"The verified Gaia counterpart {designation} is missing or duplicated in the cutout."
                )
            return int(matches[0])
    if target_ra is not None and target_dec is not None:
        target = SkyCoord(target_ra, target_dec, unit="deg")
        coords = SkyCoord(gaia["ra"], gaia["dec"], unit="deg")
        sep2 = target.separation(coords).degree
    else:
        logger.warning(
            "Cached source lacks target coordinates; picking the star nearest "
            "the cutout centre. Re-run with use_cache=False to refresh the cache."
        )
        centre = (source.size - 1) / 2
        x = np.asarray(gaia[f"sector_{source.sector}_x"], dtype=float)
        y = np.asarray(gaia[f"sector_{source.sector}_y"], dtype=float)
        sep2 = (x - centre) ** 2 + (y - centre) ** 2
    return int(np.nanargmin(sep2))


def _validate_prior(prior):
    if prior is None:
        return None
    prior = float(prior)
    if not np.isfinite(prior) or prior <= 0:
        raise ValueError(f"prior must be a positive float or None, got {prior!r}")
    return prior


def _cache_label(target):
    return target.replace(" ", "").replace("/", "_").replace("\\", "_")


def _load_source_cache(path, target, size, limit_mag, sector, transient=None):
    if not path.is_file():
        return None
    try:
        with path.open("rb") as stream:
            source = pickle.load(stream)
        if (
            getattr(source, "source_schema_version", None) == SOURCE_SCHEMA_VERSION
            and _has_target_coords(source)
            and source.requested_target == target
            and source.size == size
            and source.limit_mag == limit_mag
            and getattr(source, "transient", None) == transient
            and (not isinstance(sector, int) or source.sector == sector)
        ):
            return source
        logger.info(f"Rebuilding TGLC source cache {path} for the current model.")
    except (
        OSError,
        pickle.UnpicklingError,
        EOFError,
        AttributeError,
        ImportError,
        MemoryError,
    ) as exc:
        logger.warning(f"Cached source unreadable ({exc}); rebuilding.")
    return None


def _save_source_cache(path, source):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            pickle.dump(source, stream, pickle.HIGHEST_PROTOCOL)
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def get_tglc_lc(
    target_name,
    sector=None,
    size=50,
    limit_mag=16,
    photometry="auto",
    cache_dir=None,
    use_cache=True,
    verbose=True,
    cancel_check=None,
    prior=0.1,
    *,
    saturation_limit=DEFAULT_SATURATION_LIMIT,
    saturation_dilation=DEFAULT_SATURATION_DILATION,
):
    """Run the TGLC ePSF pipeline for a single target and return a TessLightCurve.

    This function downloads an FFI cutout via TESScut, runs the TGLC effective
    PSF photometry pipeline, and packages the light curve as a
    ``lightkurve.TessLightCurve`` object.  Both the aperture and PSF products
    are attached as extra columns; ``photometry`` selects which one becomes
    the primary ``flux`` column.

    Parameters
    ----------
    target_name : str
        Target identifier resolved by MAST (e.g. "TIC 12345", "TOI-1234").
    sector : int or None
        TESS sector to extract.  ``None`` selects the first available
        sector, ``-1`` the latest available sector, and a positive
        integer that specific sector.
    size : int
        Side length in pixels of the TESScut FFI cutout (default 50).
    limit_mag : float
        Faintest TESS magnitude of the TIC catalog query used to cross-match
        TIC IDs (default 16).  It does not limit the PSF model: every Gaia
        star in the cutout (G < 25) is fitted regardless.
    photometry : str
        Which light curve becomes the primary ``flux`` column:
        ``"auto"`` (default) lets :func:`_choose_photometry` decide,
        ``"aperture"`` or ``"psf"`` force a specific product.
    cache_dir : str or None
        Directory for cached FFI cutouts and ePSF models.  ``None`` uses
        ``~/.tglc``.  Re-running the same target/sector/size reloads the
        cached ``Source_cut`` pickle and ``e_psf`` array instead of
        re-downloading and re-fitting (the ePSF fit dominates runtime).
    use_cache : bool
        Read from and write to ``cache_dir`` (default ``True``).  Set
        ``False`` to force a fresh download and ePSF fit.
    verbose : bool
        Print progress information.
    prior : float or None
        Width of the Gaussian prior that pulls field-star amplitudes toward
        their Gaia-predicted brightness in the per-target fit (default 0.1).
        ``None`` uses the upstream fixed-field extraction without a prior.
    saturation_limit : float or None
        Pixel saturation threshold in electrons per second. ``None`` disables it.
    saturation_dilation : int
        Number of adjacent pixel layers masked around saturated pixels.

    Returns
    -------
    lightkurve.TessLightCurve
        Calibrated light curve with BTJD times and normalized flux.  The
        primary ``flux`` column is the chosen product; ``cal_aper_flux``,
        ``cal_psf_flux``, ``aperture_flux`` and ``psf_flux`` are attached as
        extra columns, along with signed raw flux and cadence quality flags.
        ``meta`` records the selection (``FLUX_ORIGIN``,
        ``PHOT_SEL``, ``PHOT_RSN``, ``CONTAMRT``, ``APER_P2P``, ``PSF_P2P``).
    """
    valid_modes = ("auto", "aperture", "psf")
    if photometry not in valid_modes:
        raise ValueError(f"photometry must be one of {valid_modes}, got {photometry!r}")
    size = int(size)
    if not MIN_CUTSIZE <= size <= MAX_CUTSIZE:
        raise ValueError(
            f"FFI cutsize must be between {MIN_CUTSIZE} and {MAX_CUTSIZE} pixels, got {size}"
        )
    prior = _validate_prior(prior)
    config = _fit_config(11, 2, 1e-4, DEFAULT_FIT_POWER, saturation_limit, saturation_dilation)
    import lightkurve as lk

    cache_dir = Path(cache_dir) if cache_dir is not None else Path.home() / ".tglc"
    if use_cache:
        (cache_dir / "source").mkdir(parents=True, exist_ok=True)
    target_name = _normalize_tic_target(target_name)
    if not isinstance(target_name, str):
        raise TypeError("Target must be a name or a TIC identifier.")
    slug = _cache_label(target_name)
    source_sector_arg = "first" if sector is None else int(sector)
    if source_sector_arg == -1:
        source_sector_arg = "last"
    sector_tag = (
        f"s{source_sector_arg}" if isinstance(source_sector_arg, int) else source_sector_arg
    )
    source_pkl = cache_dir / "source" / f"source_{slug}_{sector_tag}_size{size}.pkl"

    source = (
        _load_source_cache(source_pkl, target_name, size, limit_mag, source_sector_arg)
        if use_cache
        else None
    )
    if source is not None:
        source.hdulist = None
        if verbose:
            logger.info(f"Loaded cached TGLC source from {source_pkl}")
    if source is None:
        source = Source_cut(target_name, size=size, sector=source_sector_arg, limit_mag=limit_mag)
        source.hdulist = None
        if use_cache and source.size == size:
            try:
                _save_source_cache(source_pkl, source)
            except (OSError, pickle.PicklingError) as exc:
                logger.warning(f"Could not cache source ({exc}).")

    A, star_info, over_size, x_round, y_round = get_psf(source)
    e_psf, _ = _get_epsf(
        A,
        source,
        over_size,
        config,
        cache_dir / "epsf" if use_cache else None,
        slug,
        no_progress_bar=not verbose,
        cancel_check=cancel_check,
    )
    flags, good = _cadence_quality(source, e_psf)
    star_idx = find_target_index(source)
    x, y = x_round[star_idx], y_round[star_idx]
    x_left, x_right, y_left, y_right = _image_bounds(source)
    if not (x_left <= x < x_right and y_left <= y < y_right):
        raise ValueError(f"The requested target {target_name!r} is outside the usable TGLC cutout.")
    near_edge = not (x_left + 2 <= x < x_right - 2 and y_left + 2 <= y < y_right - 2)

    result = _extract_target(
        A,
        source,
        star_info,
        x_round,
        y_round,
        star_idx,
        e_psf,
        prior,
        near_edge,
        flags,
        good,
        config,
    )
    cal_aper_lc, cal_psf_lc = result.cal_aperture_flux, result.cal_psf_flux
    exposure_time = _ffi_exposure(source.sector)

    # 8. Choose between aperture and PSF photometry
    contamination = result.contamination
    tess_mag = float(source.gaia[star_idx]["tess_mag"])

    if photometry == "auto":
        choice, reason, metrics = _choose_photometry(
            cal_aper_lc, cal_psf_lc, near_edge, contamination, tess_mag
        )
    else:
        choice = photometry
        reason = f"user-specified photometry='{photometry}'"
        metrics = {
            "APER_P2P": _point_to_point_scatter(cal_aper_lc),
            "PSF_P2P": _point_to_point_scatter(cal_psf_lc),
        }

    if choice == "psf":
        flux = cal_psf_lc
        flux_origin = "cal_psf_flux"
    else:
        flux = cal_aper_lc
        flux_origin = "cal_aper_flux"

    if choice == "psf" and not np.any(np.isfinite(cal_psf_lc)):
        logger.warning(
            "Selected PSF light curve has no valid cadences (target near edge?); "
            "use photometry='aperture' or 'auto'."
        )

    # 9. Build the TessLightCurve
    flux_err = np.full_like(flux, _mad_scatter(flux))

    # BTJD times (TESS Barycentric Julian Date, BJD - 2457000).
    # source.time is already BTJD, so use the btjd format directly rather than
    # adding 2457000 and labelling it "jd" (which left lc.time.value in full JD
    # and mis-aligned it against HLSP TGLC products that report BTJD).
    btjd = Time(np.ma.masked_invalid(source.time), format="btjd", scale="tdb")

    lc = lk.TessLightCurve(
        time=btjd,
        flux=flux * u.dimensionless_unscaled,
        flux_err=flux_err * u.dimensionless_unscaled,
        meta={
            "AUTHOR": "TGLC",
            "TGLCVER": TGLC_VERSION,
            "PROCVER": PROCESSING_VERSION,
            "TARGETID": target_name,
            "SECTOR": source.sector,
            "CAMERA": source.camera,
            "CCD": source.ccd,
            "EXPOSURE": exposure_time,
            "FLUX_ORIGIN": flux_origin,
            "PHOT_SEL": photometry,
            "PHOT_RSN": reason,
            "CONTAMRT": contamination,
            "PRIOR": prior,
            "NEAREDGE": near_edge,
            "APER_P2P": metrics["APER_P2P"],
            "PSF_P2P": metrics["PSF_P2P"],
        },
    )
    # Keep both photometry products available on the returned light curve.
    lc["cal_aper_flux"] = cal_aper_lc
    lc["cal_psf_flux"] = cal_psf_lc
    lc["aperture_flux"] = _correct_aperture(result.aperture_flux, result.portion)
    lc["psf_flux"] = result.psf_flux
    lc["aperture_flux_raw"] = result.raw_aperture_flux
    lc["psf_flux_raw"] = result.raw_psf_flux
    lc["cadence_num"] = source.cadence
    tess_flags = np.asarray(source.quality, dtype=np.int32)
    lc["quality"] = tess_flags
    lc["tess_flags"] = tess_flags
    lc["tglc_flags"] = result.flags
    lc.sector = source.sector

    if verbose:
        logger.info(
            f"TGLC light curve for {target_name} (sector {source.sector}): "
            f"{len(lc)} cadences; photometry={choice} ({reason})"
        )

    return lc


if __name__ == "__main__":
    target = "TIC 264468702"
    size = 90
    limit_mag = 16
    sector = None
    prior = None
    transient = None

    # Output directory ~/.tglc/<target>/ -- the trailing separator is required
    # because the pipeline builds sub-paths via f-string concatenation.
    data_path = os.path.join(os.path.expanduser("~/.tglc"), target.replace(" ", ""), "")
    for _sub in ("logs", "lc", "epsf", "source"):
        os.makedirs(os.path.join(data_path, _sub), exist_ok=True)

    target_ = Catalogs.query_object(target, radius=42 * 0.707 / 3600, catalog="Gaia", version=2)
    ra = target_[0]["ra"]
    dec = target_[0]["dec"]
    coord = SkyCoord(ra=ra, dec=dec, unit=(u.degree, u.degree), frame="icrs")
    sector_table = Tesscut.get_sectors(coordinates=coord)
    sector = sector_table["sector"][0]

    catalogdata = Catalogs.query_object(str(target), radius=0.02, catalog="TIC")
    if target[0:3] == "TIC":
        name = int(target[4:])
    elif transient is not None:
        name = transient[0]
    else:
        name = int(np.array(catalogdata["ID"])[0])

    source = ffi_cut(
        target=target,
        size=size,
        local_directory=data_path,
        sector=sector,
        limit_mag=limit_mag,
        transient=transient,
    )  # sector
    source.select_sector(sector=source.sector_table["sector"][0])
    epsf(
        source,
        factor=2,
        sector=source.sector,
        target=target,
        local_directory=data_path,
        name=name,
        limit_mag=limit_mag,
        save_aper=False,
        prior=prior,
    )
