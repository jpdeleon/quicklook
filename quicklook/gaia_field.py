"""Release-aware Gaia field queries and conservative target identification."""

import re
from urllib.parse import urlencode

import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io.votable import parse
from astropy.utils.data import download_file
import numpy as np


def gaia_alias(names):
    aliases = []
    for name in names:
        match = re.fullmatch(r"Gaia\s+(DR[1-4]|EDR3)\s+(\d+)", name.strip(), re.I)
        if match:
            release, source = match.groups()
            aliases.append(
                (
                    {"DR4": 4, "DR3": 3, "EDR3": 2.5, "DR2": 2, "DR1": 1}[release.upper()],
                    f"Gaia {release.upper()} {source}",
                    int(source),
                )
            )
    return max(aliases)[1:] if aliases else (None, None)


def query_field(target, radius):
    query = f"""SELECT g.source_id, g.ra, g.dec, g.phot_g_mean_mag, g.ruwe, e.frequency
        FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.vari_eclipsing_binary AS e
        ON g.source_id=e.source_id WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),
        CIRCLE('ICRS',{target.ra.deg},{target.dec.deg},{radius.to_value(u.deg)}))"""
    url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="votable", QUERY=query)
    )
    doc = parse(download_file(url, cache=True, timeout=40, pkgname="quicklook"))
    for info in doc.iter_info():
        if info.name == "QUERY_STATUS" and info.value != "OK":
            raise ValueError(f"Gaia DR4 lookup returned {info.value}: {info.content}")
    table = doc.get_first_table().to_table().to_pandas()
    table.columns = table.columns.str.lower()
    coords = SkyCoord(table.ra.to_numpy(), table.dec.to_numpy(), unit="deg")
    table["distance"] = target.separation(coords).arcmin
    return table


def target_dr4(sources, name, source_id):
    if name and name.startswith("Gaia DR4 "):
        return source_id
    # Older releases can reassign source IDs. In a blend, leave identity open.
    close = sources.loc[np.isfinite(sources.distance) & (sources.distance <= 1 / 60), "source_id"]
    return int(close.iloc[0]) if len(close) == 1 else None
