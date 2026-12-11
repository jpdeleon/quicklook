"""Depth units for reading saved TLS results."""

import numpy as np


def result_depth_ppt(data):
    """Prefer explicit units. Older CPU TLS files store in-transit flux."""
    for key in ("depth_fraction", "depth_ppt", "depth"):
        value = data.get(key)
        if value is None:
            continue
        scalar = np.asarray(value).item()
        if key == "depth_fraction":
            return scalar * 1000
        if key == "depth_ppt":
            return scalar
        return (1 - scalar) * 1000
    return None
