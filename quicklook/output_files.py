"""Construct result names and publish complete output files."""

import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory


def result_paths(stem, candidate=None):
    image_suffix = ".png" if candidate is None else f"_p{candidate}.png"
    data_suffix = "_tls.h5" if candidate is None else f"_tls_p{candidate}.h5"
    return stem.with_name(stem.name + image_suffix), stem.with_name(stem.name + data_suffix)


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
            os.link(staged, path)


def save_figure(fig, path, *, overwrite, **kwargs):
    with atomic_output(path, overwrite) as staged:
        fig.savefig(staged, **kwargs)
