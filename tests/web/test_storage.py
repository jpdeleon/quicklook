from pathlib import Path

from quicklook.app.storage import legacy_output_notice, output_directory


def test_state_location(monkeypatch, tmp_path):
    monkeypatch.delenv("QUICKLOOK_OUTPUT_DIR", raising=False)
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path))
    assert output_directory() == tmp_path.resolve() / "quicklook" / "outputs"
    monkeypatch.setenv("QUICKLOOK_OUTPUT_DIR", str(tmp_path / "existing"))
    assert output_directory() == tmp_path.resolve() / "existing"


def test_configured_directory_keeps_existing_history(monkeypatch, tmp_path):
    from quicklook.app.jobs_db import JobsDB

    existing = JobsDB(tmp_path / "jobs.db")
    existing.save("target", "done", step_times={"tls": 5})
    monkeypatch.setenv("QUICKLOOK_OUTPUT_DIR", str(tmp_path))
    reopened = JobsDB(output_directory() / "jobs.db")
    assert reopened.recent_step_times() == [{"tls": 5}]


def test_relative_xdg_data_home_is_ignored(monkeypatch, tmp_path):
    monkeypatch.delenv("QUICKLOOK_OUTPUT_DIR", raising=False)
    monkeypatch.setenv("XDG_DATA_HOME", "relative/data")
    monkeypatch.setenv("HOME", str(tmp_path))
    expected = Path(tmp_path).resolve() / ".local" / "share" / "quicklook" / "outputs"
    assert output_directory() == expected


def test_legacy_results_produce_a_notice(tmp_path):
    legacy, active = tmp_path / "legacy", tmp_path / "active"
    legacy.mkdir()
    active.mkdir()
    assert legacy_output_notice(active, legacy) is None  # empty legacy dir
    (legacy / "TIC1_s1_pdcsap_120c.png").touch()
    notice = legacy_output_notice(active, legacy)
    assert str(legacy) in notice and "QUICKLOOK_OUTPUT_DIR" in notice
    assert legacy_output_notice(legacy, legacy) is None  # already the active dir
    assert legacy_output_notice(active, tmp_path / "missing") is None
