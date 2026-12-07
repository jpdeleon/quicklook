"""Pre-rename names of the TDV search (#102).

The transit-duration-variation search was first called the "precession" search.
This module keeps the old module names, CLI flags and keyword arguments working
for a deprecation period. It imports nothing heavy, so the CLI can use it at
start-up.
"""

import importlib
import warnings
from types import ModuleType
from typing import Any, Callable, Mapping, Optional

DEFAULT_TDV_MODE = "auto"


def deprecated_module(old: str, new: str, aliases: Mapping[str, str]) -> Callable[[str], Any]:
    """Build a module ``__getattr__`` that forwards ``old`` to ``new``.

    Call it at import time of the old module: it warns once per import, then
    resolves each attribute through ``aliases`` (old name -> new name), so both
    ``old.search_precession`` and ``old.search_tdv`` work.
    """
    warnings.warn(
        f"{old} is deprecated and will be removed; import {new} instead",
        DeprecationWarning,
        stacklevel=3,
    )
    target: ModuleType = importlib.import_module(new)

    def __getattr__(name: str) -> Any:
        try:
            return getattr(target, aliases.get(name, name))
        except AttributeError:
            raise AttributeError(f"module {old!r} has no attribute {name!r}") from None

    return __getattr__


def merge_deprecated_tdv_options(
    tdv_search: bool,
    tdv_mode: Optional[str],
    precession_search: Optional[bool] = None,
    precession_mode: Optional[str] = None,
) -> tuple[bool, str, tuple[str, ...]]:
    """Fold the deprecated ``precession_*`` options into the ``tdv_*`` ones.

    Returns ``(tdv_search, tdv_mode, used)`` where ``used`` names the deprecated
    options that were set, so the caller can warn in its own way. Raises
    ``ValueError`` when both modes are given and disagree.
    """
    used = []
    if precession_search:
        used.append("precession_search")
        tdv_search = True
    if precession_mode is not None:
        used.append("precession_mode")
        if tdv_mode is not None and tdv_mode.lower() != precession_mode.lower():
            raise ValueError(
                f"tdv_mode={tdv_mode!r} conflicts with the deprecated "
                f"precession_mode={precession_mode!r}; give only tdv_mode"
            )
        tdv_mode = precession_mode
    if tdv_mode is None:
        tdv_mode = DEFAULT_TDV_MODE
    return tdv_search, tdv_mode, tuple(used)
