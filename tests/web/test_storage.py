from quicklook.app.storage import output_directory


def test_state_location(monkeypatch, tmp_path):
    monkeypatch.delenv("QUICKLOOK_OUTPUT_DIR", raising=False)
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path))
    assert output_directory() == tmp_path / "quicklook" / "outputs"
    monkeypatch.setenv("QUICKLOOK_OUTPUT_DIR", str(tmp_path / "existing"))
    assert output_directory() == tmp_path / "existing"


def test_configured_directory_keeps_existing_history(monkeypatch, tmp_path):
    from quicklook.app.jobs_db import JobsDB

    existing = JobsDB(tmp_path / "jobs.db")
    existing.save("target", "done", step_times={"tls": 5})
    monkeypatch.setenv("QUICKLOOK_OUTPUT_DIR", str(tmp_path))
    reopened = JobsDB(output_directory() / "jobs.db")
    assert reopened.recent_step_times() == [{"tls": 5}]
