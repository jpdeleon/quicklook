"""Deprecated alias of :mod:`quicklook.tdv_quality` (renamed in #102)."""

from quicklook.tdv_compat import deprecated_module

__getattr__ = deprecated_module(
    __name__,
    "quicklook.tdv_quality",
    {},
)
