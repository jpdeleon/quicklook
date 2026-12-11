import errno

import pytest

from quicklook import output_files
from quicklook.output_files import (
    COMPANION_FIGURE_SUFFIXES,
    atomic_output,
    existing_outputs,
)


def _no_hard_links(*args, **kwargs):
    raise OSError(errno.EPERM, "Operation not permitted")


def test_no_overwrite_publishes_without_hard_links(monkeypatch, tmp_path):
    monkeypatch.setattr(output_files.os, "link", _no_hard_links)
    path = tmp_path / "result.png"
    with atomic_output(path, overwrite=False) as staged:
        staged.write_bytes(b"new")
    assert path.read_bytes() == b"new"
    assert list(tmp_path.iterdir()) == [path]


def test_no_overwrite_fallback_still_refuses_existing_file(monkeypatch, tmp_path):
    monkeypatch.setattr(output_files.os, "link", _no_hard_links)
    path = tmp_path / "result.png"
    path.write_bytes(b"original")
    with pytest.raises(FileExistsError):
        with atomic_output(path, overwrite=False) as staged:
            staged.write_bytes(b"new")
    assert path.read_bytes() == b"original"
    assert list(tmp_path.iterdir()) == [path]


def test_companion_suffixes_match_pipelines():
    from quicklook.single_event_pipeline import MONO_FIGURE_SUFFIX
    from quicklook.tdv_pipeline import TDV_FIGURE_SUFFIX, TDV_FOLDS_SUFFIX
    from quicklook.ttv_pipeline import RIVER_SUFFIX, TTV_FIGURE_SUFFIX, TTV_GALLERY_SUFFIX

    assert set(COMPANION_FIGURE_SUFFIXES) == {
        MONO_FIGURE_SUFFIX,
        TDV_FIGURE_SUFFIX,
        TDV_FOLDS_SUFFIX,
        RIVER_SUFFIX,
        TTV_FIGURE_SUFFIX,
        TTV_GALLERY_SUFFIX,
    }


@pytest.mark.parametrize(
    "name, figures, data",
    [
        ("run.1_ttv.png", True, False),
        ("run.1_tdv_folds.png", True, False),
        ("run.1_p3.png", True, False),
        ("run.1_tls_p2.h5", False, True),
    ],
)
def test_existing_outputs_finds_companions(tmp_path, name, figures, data):
    (tmp_path / name).touch()
    stem = tmp_path / "run.1"
    assert existing_outputs(stem, figures=figures, data=data) == [tmp_path / name]
    assert existing_outputs(stem, figures=not figures, data=not data) == []


def test_existing_outputs_ignores_longer_run_names(tmp_path):
    for name in ("run_trial.png", "run_trial_ttv.png", "run_trial_p2.png", "runX_p2.png"):
        (tmp_path / name).touch()
    assert existing_outputs(tmp_path / "run", figures=True, data=True) == []


def test_existing_outputs_handles_missing_directory(tmp_path):
    assert existing_outputs(tmp_path / "absent" / "run", figures=True, data=True) == []
