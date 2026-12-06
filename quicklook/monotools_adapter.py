"""Optional period posteriors for mono and duo transits with MonoTools (#42, step 4).

MonoTools (H. Osborn; Osborn et al. 2022, A&A 664, A156) fits a transit model
whose period is marginalised over the gaps a single transit allows, or over
the ``dT/n`` aliases of a duotransit, with a stellar-density prior. Quicklook
does not reimplement it: with ``--monotools`` and the package installed
(PyMC v5 backend, optionally in a separate environment), the strongest mono or duo
detection is handed to ``MonoTools.fit.monoModel`` and the sampled period
posterior is summarised into ``tls_results``.

Only ``build_planet_dict`` and ``summarise_posterior`` contain logic; they are
pure functions and are tested without MonoTools. ``run_monotools`` makes the
MonoTools calls (``lightcurve.lc.load_lc``, ``lightcurve.multilc.stack``,
``fit.monoModel.init_starpars``/``add_mono``/``add_duo``/``init_model``/
``sample_model``) as documented in the package's ``pymc`` branch.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

PLANET_NAME = "00"
DEFAULT_DRAWS = 500
DEFAULT_CHAINS = 2
MONOTOOLS_INSTALL_HINT = "Set QUICKLOOK_MONOTOOLS_PYTHON to the Python executable in a MonoTools environment for --monotools."


class MonoToolsUnavailable(ImportError):
    """MonoTools could not be imported."""


@dataclass(frozen=True)
class PeriodPosterior:
    """Weighted period samples summarised; periods in days."""

    median: float
    lower: float  # 16th percentile
    upper: float  # 84th percentile
    alias_periods: np.ndarray = field(default_factory=lambda: np.array([]))
    alias_probs: np.ndarray = field(default_factory=lambda: np.array([]))

    def as_results(self) -> dict:
        return {
            "monotools_p_median": float(self.median),
            "monotools_p_lower": float(self.lower),
            "monotools_p_upper": float(self.upper),
            "monotools_alias_periods": np.asarray(self.alias_periods, dtype=float),
            "monotools_alias_probs": np.asarray(self.alias_probs, dtype=float),
        }


def build_planet_dict(event_class: str, events, duo=None) -> dict:
    """MonoTools ``pl_dic`` for ``add_mono`` (one event) or ``add_duo`` (a pair).

    ``depth`` is a flux ratio, ``tdur`` and times in days (BTJD, matching the
    light curve passed in).
    """
    if event_class == "duo":
        if duo is None:
            raise ValueError("A duo needs its DuoPair.")
        first, second = duo.first, duo.second
        return {
            "tcen": float(first.t0),
            "tcen_2": float(second.t0),
            "tdur": float((first.duration + second.duration) / 2),
            "depth": float((first.depth + second.depth) / 2),
        }
    if event_class == "mono":
        if not events:
            raise ValueError("A mono needs at least one event.")
        ev = events[0]
        return {
            "tcen": float(ev.t0),
            "tcen_err": float(ev.duration / 10),
            "tdur": float(ev.duration),
            "depth": float(ev.depth),
        }
    raise ValueError(f"MonoTools only models mono and duo targets, not {event_class!r}.")


def _weighted_quantiles(values, weights, qs):
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cdf = np.cumsum(w)
    cdf /= cdf[-1]
    return [float(np.interp(q, cdf, v)) for q in qs]


def summarise_posterior(periods, log_weights) -> PeriodPosterior:
    """Summarise MonoTools ``per_<name>`` samples with ``logprob_marg_<name>`` weights.

    Both arrays have shape ``(chain, draw, n_alias)`` (``n_alias`` is the
    number of period gaps for a mono, of ``dT/n`` aliases for a duo). Each
    draw's alias weights are normalised in log space. The alias
    probabilities are the mean weight per alias over draws; the period
    quantiles use every (draw, alias) pair with its weight.
    """
    per = np.asarray(periods, dtype=float)
    logw = np.asarray(log_weights, dtype=float)
    if per.shape != logw.shape or per.ndim != 3:
        raise ValueError(
            f"Expected matching (chain, draw, alias) arrays, got {per.shape}, {logw.shape}."
        )
    logw = logw - logw.max(axis=-1, keepdims=True)
    w = np.exp(logw)
    w /= w.sum(axis=-1, keepdims=True)
    flat_p, flat_w = per.reshape(-1), w.reshape(-1)
    ok = np.isfinite(flat_p) & np.isfinite(flat_w) & (flat_w > 0)
    if not ok.any():
        raise ValueError("No finite weighted period samples.")
    lo, med, hi = _weighted_quantiles(flat_p[ok], flat_w[ok], (0.16, 0.5, 0.84))
    alias_probs = w.reshape(-1, per.shape[-1]).mean(axis=0)
    alias_periods = np.median(per.reshape(-1, per.shape[-1]), axis=0)
    return PeriodPosterior(med, lo, hi, alias_periods, alias_probs)


def _import_monotools():
    try:
        from MonoTools import fit, lightcurve
    except ImportError as exc:  # also catches broken optional backends
        raise MonoToolsUnavailable(f"{MONOTOOLS_INSTALL_HINT} ({exc})") from exc
    return fit, lightcurve


def run_monotools(
    tic: int,
    time,
    flux,
    flux_err,
    planet: dict,
    event_class: str,
    rho_star: float | None = None,
    savefileloc: str | None = None,
    n_draws: int = DEFAULT_DRAWS,
    n_chains: int = DEFAULT_CHAINS,
) -> PeriodPosterior:
    """Fit ``planet`` with MonoTools and return its period posterior.

    ``flux`` is normalised to 1 (``norm1``); time in BTJD (``jd_base`` 2457000).
    Raises ``MonoToolsUnavailable`` when the package is missing.
    """
    interpreter = os.environ.get("QUICKLOOK_MONOTOOLS_PYTHON")
    if interpreter:
        options = dict(
            tic=int(tic),
            planet=planet,
            event_class=event_class,
            rho_star=rho_star,
            savefileloc=os.fspath(savefileloc) if savefileloc else None,
            n_draws=n_draws,
            n_chains=n_chains,
        )
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            np.savez(folder / "lc.npz", time=time, flux=flux, flux_err=flux_err)
            (folder / "options.json").write_text(json.dumps(options))
            env = os.environ.copy()
            env.pop("QUICKLOOK_MONOTOOLS_PYTHON")
            try:
                proc = subprocess.run([interpreter, __file__, tmp], env=env, check=False)
            except FileNotFoundError as exc:
                raise MonoToolsUnavailable(f"{MONOTOOLS_INSTALL_HINT} ({exc})") from exc
            if proc.returncode == 3:
                raise MonoToolsUnavailable(MONOTOOLS_INSTALL_HINT)
            proc.check_returncode()
            with np.load(folder / "posterior.npz") as summary:
                return PeriodPosterior(
                    float(summary["median"]),
                    float(summary["lower"]),
                    float(summary["upper"]),
                    summary["alias_periods"],
                    summary["alias_probs"],
                )
    fit, lightcurve = _import_monotools()
    single = lightcurve.lc()
    single.load_lc(
        np.asarray(time, dtype=float),
        np.asarray(flux, dtype=float),
        np.asarray(flux_err, dtype=float),
        flx_system="norm1",
        src="quicklook",
        mission="tess",
        jd_base=2457000,
    )
    stacked = lightcurve.multilc(int(tic), "tess", load=False, do_search=False)
    stacked.stack([single])
    # MonoTools 1.0 reads this TIC row during construction even for a local
    # light curve. Supply its documented broad fallback for surface gravity.
    import pandas as pd

    stacked.all_ids["tess"]["data"] = pd.Series({"logg": 4.3, "e_logg": 1.0})
    model = fit.monoModel(int(tic), "tess", lc=stacked, savefileloc=savefileloc)
    if rho_star is not None and np.isfinite(rho_star) and rho_star > 0:
        model.init_starpars(rhostar=[float(rho_star), 0.3 * rho_star, 0.3 * rho_star])
    else:
        model.init_starpars()
    add = model.add_duo if event_class == "duo" else model.add_mono
    add(dict(planet), PLANET_NAME)
    model.init_model()
    model.sample_model(n_draws=n_draws, n_chains=n_chains, cores=n_chains, overwrite=True)
    if f"logprob_marg_{PLANET_NAME}" not in model.trace.posterior:
        model.assess_period_from_posterior()
    post = model.trace.posterior
    return summarise_posterior(
        post[f"per_{PLANET_NAME}"].values, post[f"logprob_marg_{PLANET_NAME}"].values
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    options = json.loads((folder / "options.json").read_text())
    with np.load(folder / "lc.npz") as lc:
        try:
            result = run_monotools(**options, **lc)
        except MonoToolsUnavailable as exc:
            print(exc, file=sys.stderr)
            sys.exit(3)
    np.savez(folder / "posterior.npz", **asdict(result))
