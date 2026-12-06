"""Stellar density for the single-event search, with its source.

The duration grid, the detrending window and the duo alias ranking all scale
with the host's mean density. Catalogue values come from ExoFOP (mass and
radius, or surface gravity and radius). When neither is available the search
used to assume solar density silently; it now uses a broad log-normal prior
instead and records ``source="prior"`` so the result can be flagged.

The prior is placed on ``log10(rho)`` rather than linearly on ``rho``: a
linear (uniform or Gaussian) prior on the circular-orbit density biases the
impact parameter and radius ratio (Gilbert et al. 2022, AJ 164, 92). Because
the central transit duration scales as ``rho^-1/3``, a log-normal prior keeps
the duration prior symmetric in log space. Transit-derived densities
(Sandford & Kipping 2017) need a fitted light curve and are left to the fit.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from quicklook.utils import get_params_from_exofop

LOGG_SUN = 4.438  # cgs; IAU 2015 nominal solar surface gravity
PRIOR_LOG10_RHO = 0.0  # centred on solar density
PRIOR_SIGMA_DEX = 0.5  # 2 sigma spans 0.1-10 rho_sun: late M dwarfs to subgiants
BOUND_SIGMAS = 2.0  # width used when a single bound (window, grid edge) is needed

SOURCE_MASS_RADIUS = "exofop_mass_radius"
SOURCE_LOGG_RADIUS = "exofop_logg_radius"
SOURCE_PRIOR = "prior"


@dataclass(frozen=True)
class StellarDensity:
    """Mean stellar density in solar units.

    ``sigma_dex`` is the 1-sigma width in log10. Catalogue values are used as
    point estimates (``sigma_dex = 0``), as before; only the prior is broad.
    """

    value: float
    source: str
    sigma_dex: float = 0.0

    @property
    def is_prior(self) -> bool:
        return self.source == SOURCE_PRIOR

    @property
    def low(self) -> float:
        """Lower bound (BOUND_SIGMAS below): the longest durations."""
        return float(self.value * 10 ** (-BOUND_SIGMAS * self.sigma_dex))

    @property
    def high(self) -> float:
        """Upper bound (BOUND_SIGMAS above): the shortest durations."""
        return float(self.value * 10 ** (BOUND_SIGMAS * self.sigma_dex))


PRIOR_DENSITY = StellarDensity(10**PRIOR_LOG10_RHO, SOURCE_PRIOR, PRIOR_SIGMA_DEX)


def _positive(params, key) -> float | None:
    try:
        value = float(params[key])
    except (TypeError, KeyError, ValueError):
        return None
    return value if np.isfinite(value) and value > 0 else None


def density_from_mass_radius(params) -> float | None:
    """M / R^3 in solar units from an ExoFOP stellar-parameter dict, or None."""
    radius, mass = _positive(params, "srad"), _positive(params, "mass")
    if radius is None or mass is None:
        return None
    return mass / radius**3


def density_from_logg_radius(params) -> float | None:
    """g / R in solar units (rho = 3 g / 4 pi G R), or None."""
    radius = _positive(params, "srad")
    try:
        logg = float(params["logg"])
    except (TypeError, KeyError, ValueError):
        return None
    if radius is None or not np.isfinite(logg):
        return None
    return 10 ** (logg - LOGG_SUN) / radius


def _candidate_rows(exofop_data) -> list:
    """TIC row (index 1, as the summary panel uses), the newest entry, then the rest."""
    entries = list((exofop_data or {}).get("stellar_parameters") or [])
    latest = get_params_from_exofop(exofop_data or {}, name="stellar_parameters")
    return entries[1:2] + ([latest] if latest else []) + entries[::-1]


def stellar_density(exofop_data) -> StellarDensity:
    """Best available density: mass and radius, then logg and radius, then the prior.

    Each method is tried on every row before falling back to the next, so a
    row with a mass is preferred over one with only a surface gravity. The
    newest entry alone can lack a mass (e.g. TOI-2180).
    """
    rows = [r for r in _candidate_rows(exofop_data) if isinstance(r, dict)]
    for method, source in (
        (density_from_mass_radius, SOURCE_MASS_RADIUS),
        (density_from_logg_radius, SOURCE_LOGG_RADIUS),
    ):
        for params in rows:
            value = method(params)
            if value is not None:
                return StellarDensity(float(value), source)
    return PRIOR_DENSITY
