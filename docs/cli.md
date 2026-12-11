# CLI Reference

QuickLook provides a unified Typer-based CLI (`ql`) with subcommands.

## Global help

```bash
ql --help
```

Shows available subcommands: `run`, `read-tls`, `rank-tls`, `shared-epochs`, `gui`.

---

## `ql run` -- Run QuickLook analysis

```bash
ql run --name TARGET [options]
```

### Required

| Flag | Description |
|------|-------------|
| `--name NAME` | Target name (TOI, TIC, or common name) |

### Observation selection

| Flag | Default | Description |
|------|---------|-------------|
| `--sector SECTOR` | `-1` (latest) | TESS sector number |
| `--pipeline PIPELINE` | `spoc` | Light curve pipeline: `spoc`, `tess-spoc`, `qlp`, `cdips`, `pathos`, `tglc`, `tasoc`, `t16` |
| `--fluxtype TYPE` | `pdcsap` | Light-curve type. SPOC: `pdcsap` or `sap`. TGLC: `aperture`, `psf`, or `auto` |
| `--exptime SECONDS` | auto | Exposure time in seconds |
| `--quality-bitmask MASK` | `default` | Quality mask: `none`, `default`, `hard`, `hardest` |

### Detrending

| Flag | Default | Description |
|------|---------|-------------|
| `--flatten-method METHOD` | `biweight` | Detrending method: any [wotan](https://github.com/hippke/wotan) method, `gp-joint` for simultaneous rotation-GP transit searches (supports `--ttv-search`, not combinable with `--tdv-search`, `--window-length`, `--sigma-clip-flat` or `--gp-kernel*`), or `notch`/`locor` (see [Notch and LOCoR](pipeline.md#notch-and-locor)) |
| `--window-length DAYS` | auto | Detrending window length in days (0 = auto-optimize); for `locor` this is the rotation period instead (0/unset = auto-estimate via GLS) |
| `--edge-cutoff DAYS` | `0.1` (Wotan), none (gp-joint) | Cut this many days from each edge of the data and of every gap longer than 1 d; with `--flatten-method gp-joint`, trimming happens only when this is given |
| `--gp-segment-gap DAYS` | none | With `--flatten-method gp-joint`: split the search at gaps longer than DAYS (e.g. `10` between sectors); each segment is normalized by its median and a quartic polynomial and gets its own GP filter and mean |
| `--sigma-clip-raw LO HI` | `10 5` | Sigma clipping on raw light curve before flattening |
| `--sigma-clip-flat LO HI` | none | Sigma clipping on flattened light curve |
| `--gp-kernel KERNEL` | `periodic_auto` | GP kernel: `periodic_auto`, `periodic`, `squared_exp` |
| `--gp-kernel-size N` | `5` | GP kernel size |

### Period search

| Flag | Default | Description |
|------|---------|-------------|
| `--pg-method METHOD` | `gls` | Periodogram method: `gls`, `ls`, or `bls` |
| `--period-limits MIN MAX` | auto | TLS search range in days (the GLS rotation search keeps its full range) |
| `--phase-xlim HALF_WIDTH` | auto | Phase half-width for transit/eclipse panels |
| `--circumbinary-search` | off | Fit a detached eclipsing binary and search for individual dips in its residuals. Accepts `--eb-catalog` and repeatable `--lc-file` ([usage](circumbinary-search.md)). |
| `--single-event-search` | off | Also search for single transits and pair two into a duotransit, and classify the target as `none`/`mono`/`duo`/`periodic` (see [Single-transit search](single-transit.md)) |
| `--ttv-fixed-shape` | off | With `--flatten-method gp-joint --ttv-search`, fix the folded depth and ephemeris duration when fitting individual times. |
| `--ttv-null N` | 0 (off) | With `--ttv-search`, vet a TTV detection against an empirical null: off-phase controls at 0.25/0.5/0.75 in phase and N constant-period injections away from the real transits (~20 is typical). Also rejects O−C that follows the local flux slope or the rotation phase ([docs](ttv-search.md#empirical-null-for-active-stars)) |
| `--ttv-window N` | 1 | With `--ttv-search`, search ±N transit durations around each predicted time (capped at 0.45 P; the default 1 is capped at 0.25 P) for large TTVs. The per-transit SNR cut rises with the width ([docs](ttv-search.md#large-ttvs)) |
| `--ttv-search` | off | Fit each transit of the `--custom-ephem` ephemeris when given (whatever TLS found), else of a periodic TLS signal (or of 3+ chained single events), separately and test the O−C for transit-timing variations. Also writes `*_ttv.png` and `*_ttv_transits.png` from local-baseline timing on the raw flux, seeded by the timed ephemeris or else the TOI/`--custom-ephem` one (see [TTV search](ttv-search.md)) |

### Ephemeris

| Flag | Default | Description |
|------|---------|-------------|
| `--custom-ephem Tc Tcerr P Perr Tdur Tdurerr` | none | Custom ephemeris (6 values in days) |
| `--mask-ephem` | off | Mask known transits before detrending |
| `--use-priors` | off | Use ExoFOP stellar params as TLS priors |

### Output

| Flag | Default | Description |
|------|---------|-------------|
| `--outdir DIR` | `.` | Output directory |
| `--suffix TEXT` | none | Suffix appended to output filenames |
| `--survey NAME` | `dss1` | Archival image survey for overlay |
| `--show-simbad` | off | Overplot nearby SIMBAD objects on the archival image |
| `--save` | off | Save figure (.png) and TLS results (.h5) |
| `--verbose` | off | Print detailed progress |
| `--overwrite` | off | Overwrite existing output files. Without it, a run stops before analysis if its figure, HDF5, companion figures (`_ttv.png`, `_tdv.png`, …) or iterative-candidate files (`_pN.png`, `_tls_pN.h5`) already exist. |

### Multi-sector / multi-pipeline mode

| Flag | Default | Description |
|------|---------|-------------|
| `--each-sector` | off | Run on every available sector individually |
| `--each-pipeline` | off | Run on every available pipeline for the latest sector (mutually exclusive with `--each-sector`) |
| `-j, --jobs N` | `1` | Number of parallel jobs for `--each-sector` |
| `--nice INC` | unchanged | Lower CPU priority by this increment (POSIX; e.g. `19` = lowest) |
| `--cores N` | auto | CPU cores used by TLS per run |

### Examples

```bash
# Basic run on latest sector
ql run --name TOI-1234 --save --verbose

# Specific sector and pipeline
ql run --name TOI-125.01 --sector 2 --pipeline qlp

# Custom detrending
ql run --name HD209458 --flatten-method cosine --window-length 0.3

# Restrict period search range
ql run --name TOI-125.01 --period-limits 1 5

# Run all sectors, save results
ql run --name TOI-125.01 --each-sector --save

# Run all sectors with 4 parallel workers
ql run --name TOI-125.01 --each-sector -j 4 --save

# Run every available pipeline on the latest sector
ql run --name TOI-125.01 --each-pipeline --save

# TGLC PSF photometry with nearby SIMBAD objects overlaid
ql run --name TOI-125.01 --pipeline tglc --fluxtype psf --show-simbad --save

# Pipe output to a log file
ql run --name TIC-52368076 --verbose --save | tee output.log
```

> Underscore-style flags (`--flatten_method`) are also accepted as equivalents
> to hyphen-style flags (`--flatten-method`).

---

## `ql read-tls` -- Read TLS results

Scan a directory of `.h5` TLS output files and produce a summary CSV:

```bash
ql read-tls OUTPUT_DIR
```

This creates `OUTPUT_DIR_tls.csv` with columns for period, depth, SDE, and other
TLS metrics. Useful for ranking candidates after batch processing.

| Flag | Default | Description |
|------|---------|-------------|
| `--param, -p PARAM` | `SDE_tls` | Parameter to sort by |

---

## `ql rank-tls` -- Rank candidates

Filter and rank candidates from the CSV produced by `read-tls`:

```bash
ql rank-tls OUTPUT_DIR --output-dir ranked
```

This copies the plots of candidates that pass the filters into the `ranked/`
directory, sorted by Signal Detection Efficiency (SDE).

| Flag | Default | Description |
|------|---------|-------------|
| `--csv-path PATH` | auto | Path to the existing CSV (auto-generated if omitted) |
| `--output-dir DIR` | `{input_dir}/temp` | Output directory for ranked plots |
| `--column COL` | `SDE_tls` | Column to sort by |
| `--remove-filter` | off | Skip filtering (rank all candidates) |
| `--use-ascending` | off | Sort ascending instead of descending |
| `--min-sde N` | `5.0` | Minimum SDE threshold |
| `--min-depth N` | `1.0` | Minimum transit depth (ppt) |
| `--max-depth N` | `100.0` | Maximum transit depth (ppt) |

## `ql shared-epochs` -- Flag single events shared across targets

```bash
ql shared-epochs INPUT_DIR [--tol 0.25] [--min-targets 3]
```

| Option | Default | Description |
|--------|---------|-------------|
| `INPUT_DIR` | required | Directory of `*_tls.h5` files from one batch (run with `--single-event-search`) |
| `--tol` | 0.25 | Events within this many days of each other are nearby |
| `--min-targets` | 3 | Distinct targets with nearby events that make an event shared |

Writes `<INPUT_DIR>_shared_events.csv` and `<INPUT_DIR>_shared_targets.csv`.
Mono/duo targets whose events are all shared get `event_class_vetted =
systematic`. See [batch processing](batch.md).
