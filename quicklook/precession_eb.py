"""Deprecated alias of :mod:`quicklook.tdv_eb` (renamed in #102)."""

from quicklook.tdv_compat import deprecated_module

__getattr__ = deprecated_module(
    __name__,
    "quicklook.tdv_eb",
    {
        "search_eb_precession": "search_eb_tdv",
        "assess_eb_precession": "assess_eb_tdv",
        "EBPrecessionResult": "EBTdvResult",
    },
)
