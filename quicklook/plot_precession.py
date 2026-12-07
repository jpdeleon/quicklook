"""Deprecated alias of :mod:`quicklook.plot_tdv` (renamed in #102)."""

from quicklook.tdv_compat import deprecated_module

__getattr__ = deprecated_module(
    __name__,
    "quicklook.plot_tdv",
    {
        "plot_precession": "plot_tdv",
        "plot_eb_precession": "plot_eb_tdv",
    },
)
