"""Mission light curves and catalog priors for a single eclipsing binary."""

from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from lightkurve.utils import KeplerQualityFlags, TessQualityFlags


def identifier(value):
    return str(value).replace(" ", "").casefold()


def catalog_row(path, target):
    if path is None:
        return {}
    table = pd.read_csv(path, dtype={"target": str})
    if "target" not in table:
        raise ValueError("EB catalog requires a target column")
    matches = table[table.target.map(identifier) == identifier(target)]
    if len(matches) != 1:
        raise ValueError(f"Expected one EB catalog row for {target}, found {len(matches)}")
    row = matches.iloc[0].dropna().to_dict()
    for key in (
        "period_days",
        "epoch_bjd",
        "secondary_phase",
        "radius_sum_over_a",
        "radius_ratio",
        "mass_ratio",
        "inclination_deg",
        "eccentricity",
        "omega_deg",
        "flux_ratio",
    ):
        if key in row:
            row[key] = float(row[key])
            if not np.isfinite(row[key]):
                raise ValueError(f"Invalid catalog value for {key}")
    return row


def archive_files(target, pipeline, sector, exptime, directory):
    import lightkurve as lk
    from astroquery.mast import Observations

    mission = "K2" if pipeline.lower() == "everest" else "TESS"
    selection = {"author": pipeline, "mission": mission, "exptime": exptime}
    if sector not in ("all", -1):
        selection["campaign" if mission == "K2" else "sector"] = sector
    result = lk.search_lightcurve(target, **selection)
    if not len(result):
        raise ValueError(f"No {pipeline} light curves for {target}")
    table = result.table
    if np.any(np.asarray(table["distance"], float) > 1):
        raise ValueError("Archive search includes neighboring targets; supply exact target FITS")
    if sector == -1:
        table = table[table["sequence_number"] == max(table["sequence_number"])]
    paths = []
    for row in table:
        path = Path(directory) / Path(row["productFilename"]).name
        status, message, _ = Observations.download_file(row["dataURI"], local_path=str(path))
        if status != "COMPLETE":
            raise ValueError(f"Could not download {path.name}: {message}")
        paths.append(path)
    return paths


def read_curves(paths, quality, fluxtype):
    frames, sources = [], []
    for path in paths:
        with fits.open(path, memmap=False) as hdus:
            header = hdus[0].header.copy()
            header.update(hdus[1].header)
            data = hdus[1].data
            everest = {"FCOR", "FRAW", "FRAW_ERR"}.issubset(data.names)
            tess = "TICID" in header
            column = (
                ("FRAW" if fluxtype == "sap" else "FCOR")
                if everest
                else ("SAP_FLUX" if fluxtype == "sap" else "PDCSAP_FLUX")
            )
            error = "FRAW_ERR" if everest else column + "_ERR"
            if column not in data.names or error not in data.names:
                raise ValueError(f"{path}: missing {column} or {error}")
            if header.get("TIMESYS", "TDB").upper() != "TDB":
                raise ValueError(f"{path}: expected BJD in TDB")
            ref = header.get("BJDREFI", 2454833 if everest else None)
            if ref is None:
                raise ValueError(f"{path}: missing BJDREFI")
            time = data["TIME"].astype(float) + (ref + header.get("BJDREFF", 0))
            flags = data["QUALITY" if "QUALITY" in data.names else "SAP_QUALITY"].astype("int64")
            mask_type = TessQualityFlags if tess else KeplerQualityFlags
            good = mask_type.create_quality_mask(flags, quality)
            if everest and quality != "none":
                # Apply the selected K2 bitmask to spacecraft flags. The EVEREST
                # fit exclusions can include real eclipses; preserve them for vetting.
                good &= (flags & (1 << 23)) == 0
            flux = data[column].astype(float)
            raw = data["FRAW" if everest else "SAP_FLUX"].astype(float)
            err = data[error].astype(float)
            good &= np.isfinite(time + flux + err) & (err > 0)
            if good.sum() < 20:
                raise ValueError(f"{path}: fewer than 20 usable cadences")
            exposure = float(header.get("TIMEDEL", np.median(np.diff(time[good]))))
            if not np.isfinite(exposure) or exposure <= 0:
                raise ValueError(f"{path}: invalid exposure time")
            source = dict(
                file=Path(path).name,
                target=str(header.get("OBJECT", "")).strip(),
                segment=int(
                    header.get("CAMPAIGN", header.get("SECTOR", header.get("QUARTER", -1)))
                ),
                mission="K2" if everest else ("TESS" if tess else "Kepler"),
                archive_id=str(header.get("KEPLERID", header.get("TICID", ""))),
                pipeline="EVEREST" if everest else header.get("ORIGIN", ""),
                cadences_total=len(time),
                cadences_used=int(good.sum()),
                quality_bitmask=quality,
                flux=column,
                time_reference=float(ref),
                exposure_days=exposure,
                version=str(header.get("VERSION", header.get("DATA_REL", ""))),
            )
            if not source["target"]:
                raise ValueError(f"{path}: missing OBJECT identifier")
            frames.append(
                pd.DataFrame(
                    dict(
                        time=time[good],
                        flux=flux[good],
                        raw_flux=raw[good],
                        error=err[good],
                        quality=flags[good],
                        source=len(sources),
                    )
                )
            )
            sources.append(source)
    if len({identifier(s["target"]) for s in sources}) != 1:
        raise ValueError("FITS files contain different targets")
    frame = pd.concat(frames, ignore_index=True).sort_values("time").reset_index(drop=True)
    if frame.time.duplicated().any():
        raise ValueError("Overlapping cadences: select one data product per segment")
    return frame, sources
