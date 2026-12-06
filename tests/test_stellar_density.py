"""Stellar density source selection and the broad prior (#42, Step 2)."""

import numpy as np
import pytest

from quicklook.duo import duration_likelihood, marginal_duration_likelihood
from quicklook.single_event import central_duration
from quicklook.stellar_density import (
    LOGG_SUN,
    PRIOR_DENSITY,
    SOURCE_LOGG_RADIUS,
    SOURCE_MASS_RADIUS,
    SOURCE_PRIOR,
    stellar_density,
)


def _exofop(*rows):
    return {"stellar_parameters": list(rows)}


def test_mass_and_radius_give_catalogue_density():
    density = stellar_density(_exofop({"srad": "2.0", "mass": "1.0", "sdate": "2020-01-01"}))
    assert density.value == pytest.approx(1.0 / 8.0)
    assert density.source == SOURCE_MASS_RADIUS
    assert density.sigma_dex == 0.0
    assert density.low == density.high == density.value


def test_logg_and_radius_used_when_mass_missing():
    row = {"srad": "0.5", "mass": "", "logg": str(LOGG_SUN + 0.5), "sdate": "2021-01-01"}
    density = stellar_density(_exofop(row))
    assert density.source == SOURCE_LOGG_RADIUS
    assert density.value == pytest.approx(10**0.5 / 0.5)


def test_mass_radius_preferred_over_logg_in_another_row():
    rows = (
        {"srad": "1.0", "mass": "", "logg": "4.0", "sdate": "2026-01-01"},
        {"srad": "1.0", "mass": "0.8", "sdate": "2019-01-01"},
    )
    density = stellar_density(_exofop(*rows))
    assert density.source == SOURCE_MASS_RADIUS
    assert density.value == pytest.approx(0.8)


@pytest.mark.parametrize(
    "exofop",
    [
        None,
        {},
        _exofop(),
        _exofop({"srad": None, "mass": None}),
        _exofop({"srad": "-1", "mass": "1"}),
    ],
)
def test_missing_parameters_fall_back_to_broad_prior(exofop):
    density = stellar_density(exofop)
    assert density is PRIOR_DENSITY
    assert density.source == SOURCE_PRIOR
    assert density.is_prior
    assert density.sigma_dex > 0
    assert density.low < density.value < density.high


def test_marginal_likelihood_matches_point_value_without_width():
    duration, period = 0.2, 30.0
    expected = duration_likelihood(duration, central_duration(period, 0.7))
    assert marginal_duration_likelihood(duration, period, 0.7, 0.0) == pytest.approx(expected)


def test_prior_keeps_long_durations_plausible():
    # A 20 h transit at P = 10 d is far beyond the solar-density central
    # duration (~5 h) and gets only the eccentric tail as a point estimate;
    # a low-density (evolved) host makes it ordinary under the broad prior.
    duration, period = 20 / 24, 10.0
    point = marginal_duration_likelihood(duration, period, 1.0, 0.0)
    broad = marginal_duration_likelihood(duration, period, 1.0, PRIOR_DENSITY.sigma_dex)
    assert broad > 100 * point
    assert np.isfinite(broad)
