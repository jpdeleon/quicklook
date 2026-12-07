"""Deprecated alias of :mod:`quicklook.tdv` (renamed in #102)."""

from quicklook.tdv_compat import deprecated_module

__getattr__ = deprecated_module(
    __name__,
    "quicklook.tdv",
    {
        "search_precession": "search_tdv",
        "assess_precession": "assess_tdv",
        "fit_precession_model": "fit_tdv_model",
        "PrecessionResult": "TdvResult",
        "PrecessionModels": "TdvModels",
    },
)
