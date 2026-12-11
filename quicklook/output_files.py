"""Construct result names and publish complete output files."""

import os
import re
import shutil
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

# Companion figures written next to the primary ``<stem>.png``. Kept here as
# literals (the pipeline modules import this one); tests check that they match
# the pipelines' own suffix constants.
COMPANION_FIGURE_SUFFIXES = (
    "_mono.png",
    "_ttv.png",
    "_ttv_transits.png",
    "_river.png",
    "_tdv.png",
    "_tdv_folds.png",
)


def result_paths(stem, candidate=None):
    image_suffix = ".png" if candidate is None else f"_p{candidate}.png"
    data_suffix = "_tls.h5" if candidate is None else f"_tls_p{candidate}.h5"
    return stem.with_name(stem.name + image_suffix), stem.with_name(stem.name + data_suffix)


def existing_outputs(stem, *, figures, data):
    """Files a run of ``stem`` would write that are already on disk.

    Covers the primary figure and HDF5, every companion figure and the
    iterative-search candidates (``_p<N>.png`` and ``_tls_p<N>.h5``), so a
    no-overwrite run can refuse before it publishes anything.
    """
    stem = Path(stem)
    png, h5 = result_paths(stem)
    wanted = []
    if figures:
        wanted += [png, *(stem.with_name(stem.name + s) for s in COMPANION_FIGURE_SUFFIXES)]
    if data:
        wanted.append(h5)
    found = [p for p in wanted if p.exists()]
    patterns = []
    if figures:
        patterns.append(re.compile(re.escape(stem.name) + r"_p\d+\.png"))
    if data:
        patterns.append(re.compile(re.escape(stem.name) + r"_tls_p\d+\.h5"))
    if patterns and stem.parent.is_dir():
        found += sorted(
            p
            for p in stem.parent.iterdir()
            if any(pattern.fullmatch(p.name) for pattern in patterns)
        )
    return found


def _publish_exclusive(staged, path):
    """Move ``staged`` to ``path`` only if ``path`` does not exist yet."""
    try:
        os.link(staged, path)
        return
    except FileExistsError:
        raise
    except OSError:
        # exFAT/FAT and some network or synced folders have no hard links.
        # Exclusive create still refuses to replace an existing file; only
        # the copy itself is no longer atomic.
        pass
    with open(staged, "rb") as src, open(path, "xb") as dst:
        shutil.copyfileobj(src, dst)


@contextmanager
def atomic_output(path, overwrite):
    """Publish only after the writer closes, without racing a no-overwrite check."""
    path = Path(path)
    with TemporaryDirectory(dir=path.parent, prefix=".quicklook-") as tmp:
        staged = Path(tmp) / path.name
        yield staged
        if overwrite:
            os.replace(staged, path)
        else:
            _publish_exclusive(staged, path)


def save_figure(fig, path, *, overwrite, **kwargs):
    with atomic_output(path, overwrite) as staged:
        fig.savefig(staged, **kwargs)
