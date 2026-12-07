"""Deprecated alias of :mod:`quicklook.tdv_pipeline` (renamed in #102)."""

from quicklook.tdv_compat import deprecated_module

__getattr__ = deprecated_module(
    __name__,
    "quicklook.tdv_pipeline",
    {
        "PrecessionMixin": "TdvMixin",
        "PRECESSION_MODES": "TDV_MODES",
        "PRECESSION_FIGURE_SUFFIX": "TDV_FIGURE_SUFFIX",
        "PRECESSION_FOLDS_SUFFIX": "TDV_FOLDS_SUFFIX",
        "AnyPrecessionResult": "AnyTdvResult",
    },
)
