"""Smoke tests for scripts/benchmark_search_models.py (issue #123 benchmark).

The harness builds ``TessQuickLook`` by hand, so a new attribute read by the
flattening or search code would break it; one tiny run keeps it honest.
"""

import csv
import importlib.util
import sys
from pathlib import Path

import pandas as pd
import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "benchmark_search_models.py"


@pytest.fixture
def bench():
    spec = importlib.util.spec_from_file_location("benchmark_search_models", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_control_label_survives_pandas_default_na(bench):
    # "null" is one of pandas' default NA strings; the control label must not be.
    assert "null" not in bench.INJECTIONS
    assert bench.CONTROL in bench.INJECTIONS
    assert bench.INJECTIONS[bench.CONTROL][0] == 0


@pytest.mark.slow
def test_tiny_run_writes_labelled_rows_for_both_modes(bench, tmp_path, monkeypatch):
    output = tmp_path / "rows.csv"
    argv = [
        "benchmark_search_models.py",
        str(output),
        "--dataset",
        "smoke",
        "--replicates",
        "1",
        "--cadences",
        "120",
        "--sectors",
        "1",
        "--activity",
        "quiet",
        "--signals",
        bench.CONTROL,
        "strong",
    ]
    monkeypatch.setattr(sys, "argv", argv)

    bench.main()

    with output.open() as stream:
        header = next(csv.reader(stream))
    assert header[:2] == ["dataset", "gtls_available"]
    rows = pd.read_csv(output)
    assert set(rows["dataset"]) == {"smoke"}
    assert rows["signal"].notna().all()
    assert sorted(rows["mode"]) == ["biweight", "biweight", "gp-joint", "gp-joint"]
    strong = rows[rows["signal"] == "strong"]
    assert strong["recovered"].all()
