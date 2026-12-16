"""Unified CLI for TESS quick-look analysis using Typer.

All heavy imports (numpy, pandas, matplotlib, lightkurve, etc.) are deferred
inside the functions that need them so that ``--help`` on any subcommand or
``read-tls`` / ``rank-tls`` execution is fast.
"""

import os
import re
from typing import Optional, Tuple

import typer

from quicklook.exceptions import InvalidInputError
from quicklook.tdv_compat import merge_deprecated_tdv_options


# --- validation helpers (stdlib / typer only) ---

_FLUXTYPE_CHOICES = {"pdcsap", "sap", "aperture", "psf", "auto"}
_PIPELINE_CHOICES = {"spoc", "tess-spoc", "tasoc", "cdips", "pathos", "qlp", "tglc", "t16"}
_BITMASK_CHOICES = {"none", "default", "hard", "hardest"}
_FLATTEN_CHOICES = {
    "biweight",
    "gp",
    "gp-joint",
    "medfilt",
    "median",
    "rspline",
    "hspline",
    "pspline",
    "lowess",
    "cofiam",
    "supersmoother",
    "savgol",
    "notch",
    "locor",
}
_GP_KERNEL_CHOICES = {"periodic_auto", "periodic", "squared_exp"}
_PG_CHOICES = {"gls", "ls", "bls"}
_TDV_MODE_CHOICES = {"auto", "planet", "eb"}


# Wotan/flattening options that have no effect on the joint GP search.
_GP_JOINT_IGNORED_OPTIONS = (
    "window_length",
    "sigma_clip_flat",
    "gp_kernel",
    "gp_kernel_size",
)
# Searches whose signal the strictly periodic joint model absorbs into the GP trend.
_GP_JOINT_INCOMPATIBLE_SEARCHES = ("tdv_search", "precession_search")


def _check_gp_joint_options(ctx: typer.Context) -> None:
    """Reject command-line options that ``--flatten-method gp-joint`` ignores or biases."""
    passed = [
        key
        for key in _GP_JOINT_IGNORED_OPTIONS
        if key in ctx.params and ctx.get_parameter_source(key).name == "COMMANDLINE"
    ]
    passed += [key for key in _GP_JOINT_INCOMPATIBLE_SEARCHES if ctx.params.get(key)]
    if passed:
        flags = ", ".join("--" + key.replace("_", "-") for key in passed)
        raise typer.BadParameter(f"--flatten-method gp-joint does not support: {flags}")


def _resolve_tdv_options(
    tdv_search: bool,
    tdv_mode: Optional[str],
    precession_search: bool,
    precession_mode: Optional[str],
) -> Tuple[bool, str]:
    """Apply the deprecated --precession-* aliases (#102) and validate the TDV mode."""
    try:
        tdv_search, tdv_mode, used = merge_deprecated_tdv_options(
            tdv_search, tdv_mode, precession_search, precession_mode
        )
    except ValueError as exc:
        raise typer.BadParameter(str(exc)) from exc
    for old in used:
        flag = "--" + old.replace("_", "-")
        new = flag.replace("precession", "tdv")
        typer.echo(f"Warning: {flag} is deprecated; use {new} instead.", err=True)
    return tdv_search, _validate_choice(tdv_mode, _TDV_MODE_CHOICES, "tdv_mode")


def _validate_choice(value: str, choices: set[str], name: str) -> str:
    low = value.lower()
    if low not in choices:
        valid = ", ".join(sorted(choices))
        raise typer.BadParameter(f"{name} must be one of: {valid}")
    return low


# --- batch helper (heavy imports inside) ---


def _parse_sector(value: str):
    """Parse ``--sector``: an integer (-1 = latest) or the string "all"."""
    text = str(value).strip().lower()
    if text == "all":
        return "all"
    try:
        return int(text)
    except ValueError:
        raise typer.BadParameter(f"--sector must be an integer or 'all', got {value!r}")


def _parse_sectors(value: str):
    """Parse ``--sectors`` such as "66-68,93" into a sorted, unique list of ints."""
    from quicklook.sector_spec import parse_sector_ranges

    try:
        return parse_sector_ranges(value)
    except ValueError as exc:
        raise typer.BadParameter(f"--sectors: {exc}") from exc


def _run_ql_for_sector(name: str, sector, pipeline: str, ql_kwargs: dict):
    """Run one TessQuickLook for ``--each-sector`` / ``--each-pipeline``.

    ``ql_kwargs`` is the same dict ``ql run`` uses for a single run, so every
    option (``--custom-ephem``, ``--window-length``, ``--sigma-clip-*``, ...)
    reaches each fanned-out run; only the target, sector and pipeline vary.
    """
    import matplotlib.pyplot as pl
    from quicklook.tql import TessQuickLook

    ql = TessQuickLook(target_name=name, sector=sector, pipeline=pipeline, **ql_kwargs)
    ql.plot_tql()
    if not ql_kwargs.get("savefig", False):
        pl.show()
    pl.close()


# --- rank-tls helpers (heavy imports inside) ---


def _is_near_integer(series, tolerance):
    import numpy as np

    fractional = series % 1
    return np.isclose(fractional, 0, atol=tolerance) | np.isclose(fractional, 1, atol=tolerance)


def _apply_rank_filters(
    df,
    tolerance: float = 0.2,
    min_depth: float = 1,
    max_depth: float = 100,
    min_SDE: float = 5,
    max_odd_even_sigma: float = 3.0,
    max_secondary_sde: float = 5.0,
    max_depth_variance_ratio: float = 0.5,
    duration_ratio_bounds: tuple = (0.3, 3.0),
    max_ruwe: float = 1.4,
):
    import numpy as np
    import pandas as pd

    df2 = df.copy()
    depth_range = (df2["depth"] >= min_depth) & (df2["depth"] < max_depth)
    errmsg = f"No candidates satisfy `{min_depth}<depth_range<{max_depth}` ppt."
    assert depth_range.sum() > 0, errmsg

    ratio_forward = _is_near_integer(df2["Prot_gls"] / df2["Porb_tls"], tolerance)
    ratio_inverse = _is_near_integer(df2["Porb_tls"] / df2["Prot_gls"], tolerance)
    not_near = ~(ratio_forward | ratio_inverse)
    errmsg = "No candidates satisfy `not_near_period_ratio`."
    assert not_near.sum() > 0, errmsg

    not_eb = ~df2["simbad_object"].fillna("").str.lower().isin(["eclipsing binary", "eclbin"])
    errmsg = "No candidates satisfy `not_EB`."
    assert not_eb.sum() > 0, errmsg

    strong_signal = df["SDE_tls"] > min_SDE
    errmsg = f"No candidates satisfy `SDE>{min_SDE}`."
    assert strong_signal.sum() > 0, errmsg

    # Advanced vetting metrics (odd-even depth mismatch, secondary eclipse,
    # per-transit depth/duration consistency, Gaia astrometric blend flag).
    # These are computed by TessQuickLook per candidate but were previously
    # dropped before reaching this filter. A metric that is NaN (not
    # computable for a given candidate, or absent from an older CSV) is
    # treated as "not flagged" rather than excluded, matching the
    # rotation-harmonic check above.
    def _numeric_column(name, default=np.nan):
        return pd.to_numeric(df2.get(name, pd.Series(default, index=df2.index)), errors="coerce")

    odd_even = _numeric_column("odd_even_mismatch")
    not_odd_even_eb = ~(odd_even.abs() > max_odd_even_sigma)
    errmsg = f"No candidates satisfy `|odd_even_mismatch|<={max_odd_even_sigma}sigma`."
    assert not_odd_even_eb.sum() > 0, errmsg

    secondary_sde = _numeric_column("secondary_sde")
    no_significant_secondary = ~(secondary_sde > max_secondary_sde)
    errmsg = f"No candidates satisfy `secondary_sde<={max_secondary_sde}`."
    assert no_significant_secondary.sum() > 0, errmsg

    depth_variance_ratio = _numeric_column("depth_variance_ratio")
    consistent_depth = ~(depth_variance_ratio > max_depth_variance_ratio)
    errmsg = f"No candidates satisfy `depth_variance_ratio<={max_depth_variance_ratio}`."
    assert consistent_depth.sum() > 0, errmsg

    duration_ratio = _numeric_column("duration_consistency_ratio")
    lo, hi = duration_ratio_bounds
    consistent_duration = duration_ratio.isna() | duration_ratio.between(lo, hi)
    errmsg = f"No candidates satisfy `duration_consistency_ratio` in {duration_ratio_bounds}."
    assert consistent_duration.sum() > 0, errmsg

    ruwe = _numeric_column("gaia_ruwe")
    not_astrometric_blend = ~(ruwe > max_ruwe)
    errmsg = f"No candidates satisfy `gaia_ruwe<={max_ruwe}`."
    assert not_astrometric_blend.sum() > 0, errmsg

    not_toi = df2["TOI"].isna() | (df2["TOI"] == "")

    exp = pd.to_numeric(
        df2.get("exptime", pd.Series(9999, index=df2.index)), errors="coerce"
    ).fillna(9999)
    count = df2.get("per_transit_count", pd.Series(0, index=df2.index))
    if count.dtype == object:
        import ast

        def _min_count(val):
            if pd.isna(val) or val == "" or val == "0":
                return 0
            try:
                parsed = ast.literal_eval(str(val))
                if isinstance(parsed, (tuple, list)) and len(parsed) > 0:
                    return min(int(x) for x in parsed)
                return int(parsed)
            except (ValueError, SyntaxError):
                return 0

        count = count.apply(_min_count)

    short_valid = (exp <= 120) & (count > 10)
    long_valid = (exp > 120) & (count > 5)
    not_sparse = short_valid | long_valid | (count == 0)

    return df2[
        depth_range
        & not_near
        & not_eb
        & strong_signal
        & not_odd_even_eb
        & no_significant_secondary
        & consistent_depth
        & consistent_duration
        & not_astrometric_blend
        & not_toi
        & not_sparse
    ]


# --- read-tls helper (heavy imports inside) ---


def _summarize_tls_to_csv(input_dir: str, param: str = "SDE_tls") -> str:
    from glob import glob
    from tqdm import tqdm
    from quicklook import h5io
    from quicklook.tls_depth import result_depth_ppt
    import pandas as pd

    files = glob(input_dir + "/*.h5")
    if not files:
        raise typer.BadParameter(f"No *.h5 files found in {input_dir}")

    records = []
    errors = []
    for file in tqdm(files, desc="Reading *.h5 files"):
        try:
            data = h5io.load(file)
            d = {
                "TOI": data.get("toiid"),
                "TIC": data.get("ticid"),
                "gaiaid": data.get("gaiaid"),
                "power_gls": data.get("power_gls")[0] if data.get("power_gls") else None,
                "SDE_tls": data.get("SDE"),
                "Porb_tls": data.get("period"),
                "Prot_gls": data.get("Prot_gls")[0] if data.get("Prot_gls") else None,
                "amp_gls": data.get("amp_gls")[0] if data.get("amp_gls") else None,
                "depth": result_depth_ppt(data),
                "per_transit_count": tuple(
                    int(x)
                    for x in (
                        data.get("per_transit_count")
                        if data.get("per_transit_count") is not None
                        else ()
                    )
                ),
                "n_planets": data.get("n_planets", 1),
                "exptime": data.get("exptime"),
                "pipeline": data.get("pipeline"),
                "flux_type": data.get("flux_type"),
                "simbad_object": data.get("simbad_obj"),
                "odd_even_mismatch": data.get("odd_even_mismatch"),
                "secondary_depth": data.get("secondary_depth"),
                "secondary_sde": data.get("secondary_sde"),
                "depth_variance_ratio": data.get("depth_variance_ratio"),
                "duration_consistency_ratio": data.get("duration_consistency_ratio"),
                "gaia_ruwe": data.get("gaia_ruwe"),
                "filename": file,
            }
            records.append(pd.Series(d))
        except Exception:
            errors.append(data.get("ticid") if data else file)

    df = (
        pd.DataFrame(records)
        .sort_values(by=param, ascending=False)
        .reset_index(drop=True)
        .drop_duplicates()
    )
    fp = input_dir.rstrip("/") + "_tls.csv"
    df.to_csv(fp, index=False)
    if errors:
        typer.echo(f"Errors reading files: {errors}", err=True)
    return fp


# --- commands ---

app = typer.Typer(
    name="ql",
    help="Quick look analysis of TESS lightcurves.",
    no_args_is_help=True,
)


@app.command()
def run(
    ctx: typer.Context,
    name: str = typer.Option(..., "--name", help="Target name"),
    sector: str = typer.Option(
        "-1",
        "--sector",
        help=(
            "TESS sector number, -1 for the last available (default), or 'all' to stitch "
            "every sector of one pipeline into a single light curve (requires --exptime "
            "in seconds as listed by MAST, e.g. 200/600/1800; needed to recover periods "
            "longer than one sector)"
        ),
    ),
    sectors: Optional[str] = typer.Option(
        None,
        "--sectors",
        help=(
            "Stitch an explicit set of sectors, e.g. '66-68' or '66-68,93' (at least two; "
            "requires --exptime). Consecutive sectors avoid the long gaps and aliasing of "
            "'--sector all' when a target was observed years apart"
        ),
    ),
    each_sector: bool = typer.Option(
        False, "--each-sector", help="Run on each available sector individually"
    ),
    each_pipeline: bool = typer.Option(
        False, "--each-pipeline", help="Run on each available pipeline for the latest sector"
    ),
    jobs: int = typer.Option(1, "--jobs", "-j", help="Number of parallel jobs"),
    nice: Optional[int] = typer.Option(
        None, "--nice", help="Lower CPU priority (POSIX; e.g. 19 = lowest)"
    ),
    cores: Optional[int] = typer.Option(None, "--cores", help="CPU cores used by TLS per run"),
    fluxtype: str = typer.Option(
        "pdcsap", "--fluxtype", help=f"Flux type ({'/'.join(_FLUXTYPE_CHOICES)})"
    ),
    pipeline: str = typer.Option(
        "SPOC", "--pipeline", help=f"Pipeline ({'/'.join(_PIPELINE_CHOICES)})"
    ),
    exptime: Optional[int] = typer.Option(None, "--exptime", help="Exposure time (minutes)"),
    quality_bitmask: str = typer.Option(
        "hard", "--quality-bitmask", help=f"Quality bitmask ({'/'.join(_BITMASK_CHOICES)})"
    ),
    flatten_method: Optional[str] = typer.Option(
        None,
        "--flatten-method",
        help=f"Flatten method (default: biweight; {'/'.join(sorted(_FLATTEN_CHOICES))})",
    ),
    gp_kernel: str = typer.Option(
        "periodic_auto", "--gp-kernel", help=f"Wotan GP kernel ({'/'.join(_GP_KERNEL_CHOICES)})"
    ),
    gp_kernel_size: int = typer.Option(5, "--gp-kernel-size", help="Wotan GP kernel size"),
    pg_method: str = typer.Option(
        "gls", "--pg-method", help=f"Periodogram method ({'/'.join(_PG_CHOICES)})"
    ),
    window_length: Optional[float] = typer.Option(
        None, "--window-length", help="Flatten window length (days); 0 = auto-optimize"
    ),
    adaptive: bool = typer.Option(
        False,
        "--adaptive",
        help="Experimental young-star detrending preset; explicit detrending options take precedence.",
    ),
    window_t14_multiplier: Optional[float] = typer.Option(
        None,
        "--window-t14-multiplier",
        help="Scale the known transit duration for detrending (default: 5). "
        "An explicit --window-length takes precedence. LOCoR uses the rotation period.",
    ),
    edge_cutoff: Optional[float] = typer.Option(
        None,
        "--edge-cutoff",
        help="Days cut from each segment edge (gaps > 1 d). Default 0.1 for Wotan "
        "flattening; with --flatten-method gp-joint, no trimming unless given.",
    ),
    gp_segment_gap: Optional[float] = typer.Option(
        None,
        "--gp-segment-gap",
        help="With --flatten-method gp-joint: gaps longer than this (days) split the light "
        "curve into segments (e.g. sectors), each with its own GP filter and mean.",
    ),
    sigma_clip_raw: Optional[Tuple[float, float]] = typer.Option(
        (10.0, 5.0), "--sigma-clip-raw", help="(sigma_lo, sigma_hi) for raw LC outlier rejection"
    ),
    sigma_clip_flat: Optional[Tuple[float, float]] = typer.Option(
        None, "--sigma-clip-flat", help="(sigma_lo, sigma_hi) for flattened LC outlier rejection"
    ),
    period_limits: Optional[Tuple[float, float]] = typer.Option(
        None, "--period-limits", help="Period limits for TLS search (low high) in days"
    ),
    extend_period_ceiling: bool = typer.Option(
        True,
        "--extend-period-ceiling/--no-extend-period-ceiling",
        help="Search TLS periods up to ~0.98x the baseline (default) instead of half "
        "the baseline; keeps long-period (2-3 transit) planets in range. Ignored if "
        "--period-limits is given.",
    ),
    phase_xlim: Optional[float] = typer.Option(
        None, "--phase-xlim", help="Phase half-width for transit/eclipse panels"
    ),
    use_priors: bool = typer.Option(
        False, "--use-priors", help="Use ExoFOP stellar params as TLS priors"
    ),
    survey: str = typer.Option("dss1", "--survey", help="Archival image survey name"),
    custom_ephem: Optional[Tuple[float, float, float, float, float, float]] = typer.Option(
        None, "--custom-ephem", help="Custom ephemeris: Tc Tcerr P Perr Tdur Tdurerr"
    ),
    outdir: str = typer.Option(".", "--outdir", help="Output directory"),
    save: bool = typer.Option(False, "--save", help="Save figure and TLS"),
    verbose: bool = typer.Option(False, "--verbose", help="Show details"),
    overwrite: bool = typer.Option(False, "--overwrite", help="Overwrite existing files"),
    show_simbad: bool = typer.Option(
        False, "--show-simbad", help="Overplot nearby SIMBAD objects on archival image"
    ),
    mask_ephem: bool = typer.Option(False, "--mask-ephem", help="Mask transits using ephemerides"),
    suffix: Optional[str] = typer.Option(None, "--suffix", help="Suffix for output filenames"),
    iterative: bool = typer.Option(
        False,
        "--iterative",
        help="Iteratively mask detected transits and re-run TLS to find additional planets",
    ),
    min_sde_iterative: float = typer.Option(
        5.0,
        "--min-sde-iterative",
        help="Minimum SDE for additional iterative candidates (default 5)",
    ),
    max_planets: Optional[int] = typer.Option(
        None,
        "--max-planets",
        help="Maximum number of planets to search for (default: until SDE < --min-sde-iterative)",
    ),
    circumbinary_search: bool = typer.Option(
        False,
        "--circumbinary-search",
        help="Search a detached eclipsing binary for individual transit candidates.",
    ),
    eb_catalog: Optional[str] = typer.Option(
        None,
        "--eb-catalog",
        help="CSV of binary priors keyed by target (epoch_bjd in BJD TDB, period_days in days).",
    ),
    lc_file: Optional[list[str]] = typer.Option(
        None,
        "--lc-file",
        help="Local Kepler, TESS SPOC or K2 EVEREST v2 FITS. Repeat for multiple segments.",
    ),
    single_event_search: bool = typer.Option(
        False,
        "--single-event-search",
        help="Also search for individual transits (mono-transits) that TLS cannot find; "
        "classifies the target as none/mono/periodic",
    ),
    monotools: bool = typer.Option(
        False,
        "--monotools",
        help="With --single-event-search, sample the period posterior of a mono or duo "
        "target with MonoTools (optional package, slow)",
    ),
    ttv_search: bool = typer.Option(
        False,
        "--ttv-search",
        help="Fit each transit of a periodic TLS signal (or of >=3 chained single events) "
        "on its own and test the O-C against a linear ephemeris for transit-timing "
        "variations; needs >=3 transits",
    ),
    ttv_window: float = typer.Option(
        None,
        "--ttv-window",
        min=0.01,
        help="With --ttv-search, search +-N transit durations around each predicted "
        "time (default 1, capped at 0.25 P) for large TTVs; capped at 0.45 P, and the "
        "per-transit SNR cut rises with the width to keep false fits rare",
    ),
    ttv_fixed_shape: bool = typer.Option(
        False,
        "--ttv-fixed-shape",
        help="With gp-joint TTV timing, fix the depth from the folded light curve and the ephemeris duration.",
    ),
    ttv_null: int = typer.Option(
        0,
        "--ttv-null",
        min=0,
        help="With --ttv-search, vet a TTV detection against an empirical null: time the "
        "light curve at the found period shifted 0.25/0.5/0.75 in phase, and N injected "
        "constant-period transits away from the real ones (0 = off; ~20 is typical). "
        "Rejects the detection if a control or an injection is as significant, or if the "
        "O-C follows the local flux slope or the rotation phase",
    ),
    tdv_search: bool = typer.Option(
        False,
        "--tdv-search",
        help="Fit the transit shape (b, Rp/Rs, T14) per sector and test for a secular "
        "drift in the impact parameter (a transit duration variation); needs >=2 stitched sectors "
        "(--sector all) spanning >=1 yr",
    ),
    tdv_mode: str = typer.Option(
        "auto",
        "--tdv-mode",
        help="TDV branch: 'planet' fits b per sector, 'eb' fits the inner-binary "
        "inclination of an eclipsing binary (give the binary period and primary-eclipse T0, "
        "e.g. via --custom-ephem), 'auto' uses 'eb' when SIMBAD lists an eclipsing binary",
    ),
    precession_search: bool = typer.Option(
        False, "--precession-search", hidden=True, help="Deprecated alias of --tdv-search"
    ),
    precession_mode: Optional[str] = typer.Option(
        None, "--precession-mode", hidden=True, help="Deprecated alias of --tdv-mode"
    ),
):
    """Run a quick-look analysis of a TESS lightcurve.

    Examples:

        ql run --name TOI-1234 --sector 27 --save --verbose
    """
    if circumbinary_search:
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from quicklook.cli.ql import sanitize_target_name
        from quicklook.circumbinary import search, save_results
        from quicklook.circumbinary_orbits import link_events
        from quicklook.circumbinary_io import archive_files, catalog_row, identifier, read_curves

        supported = {
            "name",
            "circumbinary_search",
            "eb_catalog",
            "lc_file",
            "sector",
            "sectors",
            "pipeline",
            "exptime",
            "quality_bitmask",
            "fluxtype",
            "save",
            "outdir",
            "overwrite",
        }
        unused = [
            key
            for key in ctx.params
            if key not in supported and ctx.get_parameter_source(key).name == "COMMANDLINE"
        ]
        if unused:
            raise typer.BadParameter("Unsupported circumbinary options: " + ", ".join(unused))
        fluxtype = _validate_choice(fluxtype, {"pdcsap", "sap"}, "fluxtype")
        quality_bitmask = _validate_choice(quality_bitmask, _BITMASK_CHOICES, "quality_bitmask")
        if sectors and sector != "-1":
            raise typer.BadParameter("Choose --sector or --sectors")
        if lc_file and (sectors or sector != "-1" or exptime is not None):
            raise typer.BadParameter("Select local segments using --lc-file")
        if not lc_file:
            _validate_choice(pipeline, {"spoc", "tess-spoc", "everest"}, "pipeline")
        try:
            target = sanitize_target_name(name)
            prior = catalog_row(eb_catalog, target)
            with TemporaryDirectory() as temp:
                files = lc_file or archive_files(
                    name,
                    pipeline,
                    _parse_sectors(sectors) if sectors else _parse_sector(sector),
                    exptime,
                    temp,
                )
                frame, sources = read_curves(files, quality_bitmask, fluxtype)
            if re.fullmatch(r"(tic|kic|epic)\d+", identifier(target)):
                source = sources[0]
                prefix = {"TESS": "tic", "Kepler": "kic", "K2": "epic"}[source["mission"]]
                if identifier(target) not in {
                    identifier(source["target"]),
                    prefix + source["archive_id"],
                }:
                    raise ValueError(f"FITS target {sources[0]['target']} differs from {name}")
            binary, events = search(frame, sources, prior)
            orbits = link_events(frame, binary, events, prior)
            typer.echo(
                f"{target}: binary period {binary['period_days']:.7f} d, "
                f"{len(events)} candidate events, {len(orbits['hypotheses'])} orbit hypotheses"
            )
            if save:
                output = Path(outdir) / f"{target}_circumbinary.zip"
                save_results(
                    output, target, frame, sources, prior, binary, events, overwrite, orbits=orbits
                )
                typer.echo(str(output))
        except (OSError, ValueError, InvalidInputError, ImportError) as exc:
            raise typer.BadParameter(str(exc)) from exc
        return
    if eb_catalog or lc_file:
        raise typer.BadParameter("--eb-catalog and --lc-file require --circumbinary-search")

    from concurrent.futures import ProcessPoolExecutor, as_completed
    from quicklook.cli.ql import sanitize_target_name
    from quicklook.utils import get_available_pipelines, get_available_sectors
    from quicklook.plot import dss_description
    import matplotlib.pyplot as pl
    from quicklook.tql import TessQuickLook

    if nice is not None:
        try:
            new_nice = os.nice(nice)
            if verbose:
                typer.echo(f"Process niceness set to {new_nice}")
        except (AttributeError, OSError) as e:
            typer.echo(f"Warning: could not apply --nice {nice}: {e}", err=True)

    try:
        target_name = sanitize_target_name(name)
    except InvalidInputError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(2)

    _validate_choice(fluxtype, _FLUXTYPE_CHOICES, "fluxtype")
    pipeline_lower = _validate_choice(pipeline, _PIPELINE_CHOICES, "pipeline")
    _validate_choice(quality_bitmask, _BITMASK_CHOICES, "quality_bitmask")
    if flatten_method is not None:
        flatten_method = _validate_choice(flatten_method, _FLATTEN_CHOICES, "flatten_method")
        if flatten_method == "gp-joint":
            _check_gp_joint_options(ctx)
    if gp_segment_gap is not None and flatten_method != "gp-joint":
        raise typer.BadParameter("--gp-segment-gap requires --flatten-method gp-joint")
    _validate_choice(gp_kernel, _GP_KERNEL_CHOICES, "gp_kernel")
    _validate_choice(pg_method, _PG_CHOICES, "pg_method")
    tdv_search, tdv_mode = _resolve_tdv_options(
        tdv_search,
        None if ctx.get_parameter_source("tdv_mode").name == "DEFAULT" else tdv_mode,
        precession_search,
        precession_mode,
    )

    if survey not in dss_description:
        valid = ", ".join(dss_description.keys())
        raise typer.BadParameter(f"survey must be one of: {valid}")

    if each_sector and each_pipeline:
        typer.echo("Error: --each-sector and --each-pipeline are mutually exclusive.", err=True)
        raise typer.Exit(2)

    sector_arg = _parse_sector(sector)
    if sectors is not None:
        sector_list = _parse_sectors(sectors)
        if sector != "-1" or each_sector or each_pipeline:
            typer.echo(
                "Error: --sectors cannot be combined with --sector, --each-sector or "
                "--each-pipeline.",
                err=True,
            )
            raise typer.Exit(2)
        if len(sector_list) < 2:
            typer.echo("Error: --sectors needs at least two sectors to stitch.", err=True)
            raise typer.Exit(2)
        if exptime is None:
            typer.echo(
                "Error: --sectors requires --exptime (seconds, e.g. 200, 600 or 1800) "
                "so that sectors of a single cadence are stitched.",
                err=True,
            )
            raise typer.Exit(2)
        sector_arg = sector_list
    elif sector_arg == "all":
        if each_sector or each_pipeline:
            typer.echo(
                "Error: --sector all cannot be combined with --each-sector or --each-pipeline.",
                err=True,
            )
            raise typer.Exit(2)
        if exptime is None:
            typer.echo(
                "Error: --sector all requires --exptime (seconds, e.g. 200, 600 or 1800) "
                "so that sectors of a single cadence are stitched.",
                err=True,
            )
            raise typer.Exit(2)

    if not save:
        import sys

        if not os.environ.get("DISPLAY") and sys.platform == "linux":
            typer.echo(
                "No display detected on this headless system.\n"
                "Use --save to save the figure and results to disk.",
                err=True,
            )
            raise typer.Exit(1)

    cpu_total = os.cpu_count() or 1
    if each_sector:
        tls_use_threads = cores if cores is not None else max(1, cpu_total // max(1, jobs))
    else:
        tls_use_threads = cores if cores is not None else max(1, cpu_total // 2)
    tls_use_threads = max(1, min(tls_use_threads, cpu_total))

    if each_sector and jobs * tls_use_threads > cpu_total:
        typer.echo(
            f"Warning: jobs ({jobs}) * cores ({tls_use_threads}) = "
            f"{jobs * tls_use_threads} exceeds cpu_count ({cpu_total}); "
            "expect oversubscription.",
            err=True,
        )

    # Everything except target/sector/pipeline. Built once and shared by the
    # single run and the --each-sector / --each-pipeline fan-out, so an option
    # cannot be honoured in one path and silently dropped in another.
    ql_kwargs = dict(
        exptime=exptime,
        flux_type=fluxtype,
        pg_method=pg_method,
        custom_ephem=custom_ephem,
        mask_ephem=mask_ephem,
        quality_bitmask=quality_bitmask,
        flatten_method=flatten_method,
        gp_kernel=gp_kernel,
        gp_kernel_size=gp_kernel_size,
        window_length=window_length,
        window_t14_multiplier=window_t14_multiplier,
        adaptive=adaptive,
        sigma_clip_raw=sigma_clip_raw,
        sigma_clip_flat=sigma_clip_flat,
        Porb_limits=period_limits,
        use_star_priors=use_priors,
        phase_xlim=phase_xlim,
        edge_cutoff=edge_cutoff,
        gp_segment_gap=gp_segment_gap,
        archival_survey=survey,
        show_simbad=show_simbad,
        savefig=save,
        savetls=save,
        outdir=outdir,
        verbose=verbose,
        overwrite=overwrite,
        suffix=suffix,
        tls_use_threads=tls_use_threads,
        iterative_search=iterative,
        min_sde_iterative=min_sde_iterative,
        max_planets=max_planets,
        extend_period_ceiling=extend_period_ceiling,
        single_event_search=single_event_search,
        monotools=monotools,
        ttv_search=ttv_search,
        ttv_window=ttv_window,
        ttv_null_injections=ttv_null,
        ttv_fixed_shape=ttv_fixed_shape,
        tdv_search=tdv_search,
        tdv_mode=tdv_mode,
    )

    if each_sector:
        sectors = get_available_sectors(target_name, pipeline=pipeline_lower)
        if not sectors:
            typer.echo(f"No sectors found for {target_name} with pipeline {pipeline_lower}")
            raise typer.Exit(1)

        typer.echo(f"Found {len(sectors)} sectors for {target_name}: {sectors}")
        typer.echo(f"Running with {jobs} parallel job(s), {tls_use_threads} TLS core(s) each...")

        failed = 0
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {
                executor.submit(
                    _run_ql_for_sector, target_name, sector, pipeline_lower, ql_kwargs
                ): sector
                for sector in sectors
            }
            for i, future in enumerate(as_completed(futures), 1):
                s = futures[future]
                try:
                    future.result()
                    typer.echo(f"[{i}/{len(sectors)}] sector {s}: done")
                except Exception as e:
                    typer.echo(f"[{i}/{len(sectors)}] sector {s}: FAILED - {e}")
                    failed += 1

        typer.echo(f"\nCompleted: {len(sectors) - failed}/{len(sectors)} sectors successful")
        if failed:
            raise typer.Exit(1)
        raise typer.Exit()

    if each_pipeline:
        pipelines = get_available_pipelines(target_name)
        if not pipelines:
            typer.echo(f"No pipelines found for {target_name}")
            raise typer.Exit(1)

        typer.echo(f"Found {len(pipelines)} pipelines for {target_name}: {pipelines}")
        typer.echo(
            f"Running with {jobs} parallel job(s), {tls_use_threads} TLS core(s) each, "
            "sector=-1 (latest available per pipeline)..."
        )

        failed = 0
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            futures = {
                executor.submit(_run_ql_for_sector, target_name, -1, p, ql_kwargs): p
                for p in pipelines
            }
            for i, future in enumerate(as_completed(futures), 1):
                p = futures[future]
                try:
                    future.result()
                    typer.echo(f"[{i}/{len(pipelines)}] pipeline {p}: done")
                except Exception as e:
                    typer.echo(f"[{i}/{len(pipelines)}] pipeline {p}: FAILED - {e}")
                    failed += 1

        typer.echo(f"\nCompleted: {len(pipelines) - failed}/{len(pipelines)} pipelines successful")
        if failed:
            raise typer.Exit(1)
        raise typer.Exit()

    ql = TessQuickLook(
        target_name=target_name, sector=sector_arg, pipeline=pipeline_lower, **ql_kwargs
    )
    _ = ql.plot_tql()
    if not save:
        pl.show()
    pl.close()


@app.command(name="read-tls")
def read_tls(
    input_dir: str = typer.Argument(..., help="Input directory containing *.h5 files"),
    param: str = typer.Option("SDE_tls", "--param", "-p", help="Parameter to sort by"),
):
    """Summarize TLS results from *.h5 files into a single CSV file."""
    csv_path = _summarize_tls_to_csv(input_dir, param)
    typer.echo(f"Saved: {csv_path}")


@app.command(name="shared-epochs")
def shared_epochs(
    input_dir: str = typer.Argument(..., help="Directory of *_tls.h5 files from one batch"),
    tol: float = typer.Option(
        0.25, "--tol", help="Events within this many days of each other are 'nearby'"
    ),
    min_targets: int = typer.Option(
        3, "--min-targets", help="Distinct targets with nearby events that make an event shared"
    ),
):
    """Flag single events shared by several stars (scattered light, momentum dumps).

    Writes <input_dir>_shared_events.csv (one row per event) and
    <input_dir>_shared_targets.csv (event_class_vetted = 'systematic' when all
    of a mono/duo target's events are shared).
    """
    from quicklook.shared_epochs import shared_epochs_report

    try:
        events, targets = shared_epochs_report(input_dir, tol=tol, min_targets=min_targets)
    except FileNotFoundError as e:
        raise typer.BadParameter(str(e)) from e
    stem = input_dir.rstrip("/")
    for suffix, table in (("_shared_events.csv", events), ("_shared_targets.csv", targets)):
        table.to_csv(stem + suffix, index=False)
        typer.echo(f"Saved: {stem + suffix}")
    systematic = targets[targets["event_class_vetted"] == "systematic"]
    typer.echo(
        f"{int(events['shared'].sum()) if not events.empty else 0}/{len(events)} events shared; "
        f"{len(systematic)} mono/duo target(s) re-labelled systematic"
        + (f": TIC {', '.join(str(t) for t in systematic['ticid'])}" if len(systematic) else "")
    )


@app.command(name="ttv-rate")
def ttv_rate(
    input_dir: str = typer.Argument(..., help="Directory of *_tls.h5 files from one batch"),
):
    """Compare a batch's TTV detection rate with the Kepler catalogue (Mazeh et al. 2013).

    A rate well above Kepler's (1960 KOIs, 143 with TTVs) over one or a few
    TESS sectors points to false alarms; also checks that the TTV amplitude
    does not fall with orbital period among detections.
    """
    from quicklook.ttv_rates import compare_with_kepler, format_comparison, load_records

    if not os.path.isdir(input_dir):
        raise typer.BadParameter(f"{input_dir} is not a directory")
    try:
        comparison = compare_with_kepler(load_records(input_dir))
    except ValueError as e:
        raise typer.BadParameter(str(e)) from e
    typer.echo(format_comparison(comparison))


@app.command(name="rank-tls")
def rank_tls(
    input_dir: str = typer.Argument(..., help="Directory containing the original files"),
    csv_path: Optional[str] = typer.Option(None, "--csv-path", help="Path to the CSV file"),
    output_dir: Optional[str] = typer.Option(
        None, "--output-dir", help="Output directory (default: {input_dir}/temp)"
    ),
    column: Optional[str] = typer.Option(
        None, "--column", help="Column to rank by (default: SDE_tls)"
    ),
    remove_filter: bool = typer.Option(
        False, "--remove-filter", help="Remove default filters (rank all)"
    ),
    use_ascending: bool = typer.Option(False, "--use-ascending", help="Ascending sort order"),
    min_sde: float = typer.Option(5.0, "--min-sde", help="Minimum SDE threshold"),
    min_depth: float = typer.Option(1.0, "--min-depth", help="Minimum transit depth (ppt)"),
    max_depth: float = typer.Option(100.0, "--max-depth", help="Maximum transit depth (ppt)"),
    max_odd_even_sigma: float = typer.Option(
        3.0, "--max-odd-even-sigma", help="Max odd/even transit-depth mismatch (sigma)"
    ),
    max_secondary_sde: float = typer.Option(
        5.0, "--max-secondary-sde", help="Max significance of a secondary-eclipse-like dip"
    ),
    max_depth_variance_ratio: float = typer.Option(
        0.5, "--max-depth-variance-ratio", help="Max relative scatter across per-transit depths"
    ),
    duration_ratio_bounds: Tuple[float, float] = typer.Option(
        (0.3, 3.0),
        "--duration-ratio-bounds",
        help="Allowed (min, max) observed/expected transit duration ratio",
    ),
    max_ruwe: float = typer.Option(
        1.4, "--max-ruwe", help="Max Gaia DR3 RUWE (flags likely unresolved binaries/blends)"
    ),
):
    """Copy and prefix PNG files sorted by SDE_tls or a custom column.

    Uses the CSV produced by ``read-tls``. The CSV is auto-generated from
    ``input_dir`` if not provided via ``--csv-path``.
    """
    import pandas as pd
    import shutil
    from pathlib import Path

    if csv_path is None:
        csv_path = f"{input_dir.rstrip('/')}_tls.csv"
        if not os.path.exists(csv_path):
            _summarize_tls_to_csv(input_dir)

    if output_dir is None:
        output_dir = f"{input_dir.rstrip('/')}/temp"
    else:
        output_dir = f"{input_dir.rstrip('/')}/{output_dir}"

    Path(output_dir).mkdir(exist_ok=True)

    df = pd.read_csv(csv_path)
    if column is not None:
        if column not in df.columns:
            raise typer.BadParameter(f"Column '{column}' not found in CSV.")
        df = df.sort_values(by=column, ascending=use_ascending)

    if remove_filter:
        typer.echo("Ranking all files...")
        df2 = df.copy()
    else:
        typer.echo("Applying filters to files...")
        df2 = _apply_rank_filters(
            df,
            tolerance=0.2,
            min_depth=min_depth,
            max_depth=max_depth,
            min_SDE=min_sde,
            max_odd_even_sigma=max_odd_even_sigma,
            max_secondary_sde=max_secondary_sde,
            max_depth_variance_ratio=max_depth_variance_ratio,
            duration_ratio_bounds=duration_ratio_bounds,
            max_ruwe=max_ruwe,
        )
        if len(df2) == 0:
            typer.echo(
                "No good candidates left after applying filters. Try --remove-filter.", err=True
            )
            raise typer.Exit(1)

    filenames = df2.filename.apply(lambda x: x.split("/")[-1].split("_tls.")[0] + ".png").values

    num_digits = len(str(len(filenames)))
    for idx, filename in enumerate(filenames, start=1):
        src_path = Path(input_dir, filename)
        if not src_path.exists():
            typer.echo(f"Warning: File not found: {src_path}", err=True)
            continue
        prefix = str(idx).zfill(num_digits)
        new_name = f"{prefix}_{filename}"
        dst_path = Path(output_dir, new_name)
        shutil.copy2(src_path, dst_path)
        typer.echo(f"Copied: {src_path} -> {dst_path}")


@app.command()
def gui(
    host: str = typer.Option("127.0.0.1", "--host", help="Interface to bind (default: localhost)"),
    port: int = typer.Option(5000, "--port", help="Port to listen on"),
    debug: bool = typer.Option(
        False, "--debug", help="Enable the Werkzeug debugger and auto-reloader (dev only)"
    ),
):
    """Launch the QuickLook web GUI (Flask). Needs the optional gui extra.

    Open http://<host>:<port> in a browser to run analyses interactively.
    The Werkzeug debugger exposes an interactive console, so ``--debug`` is
    opt-in; leave it off on any host other users can reach.

    Examples:

        quicklook gui
        quicklook gui --host 0.0.0.0 --port 8080
    """
    from quicklook.app.app import run_gui

    # An explicit --debug forces the debugger on; without it, defer to the
    # QUICKLOOK_DEBUG environment variable handled inside run_gui.
    run_gui(host=host, port=port, debug=True if debug else None)


if __name__ == "__main__":
    app()
