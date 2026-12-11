"""Depth units for reading saved TLS results."""

import numpy as np


def legacy_depth_fraction(value):
    """Fractional depth from an untyped ``depth`` value.

    Older results stored ``depth`` in more than one convention: CPU TLS saves
    the in-transit flux (``0.99`` for a 1 % transit), GPU TLS results before
    ``depth_fraction`` existed saved the fraction itself (``0.01``), and some
    tables carry ppt (``10``). Values above 1 are read as ppt, values below
    0.5 as a fraction, and the rest as in-transit flux. Only an eclipse deeper
    than 50 % saved without ``depth_fraction`` is misread.
    """
    value = float(value)
    if value > 1.0:
        value /= 1e3
    return value if value < 0.5 else 1.0 - value


def result_depth_ppt(data):
    """Depth in ppt, preferring the explicitly typed keys."""
    for key in ("depth_fraction", "depth_ppt", "depth"):
        value = data.get(key)
        if value is None:
            continue
        scalar = np.asarray(value).item()
        if key == "depth_fraction":
            return scalar * 1000
        if key == "depth_ppt":
            return scalar
        return legacy_depth_fraction(scalar) * 1000
    return None
