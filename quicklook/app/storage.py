"""Choose a writable output directory for the GUI."""

import os
from pathlib import Path

# Where the GUI kept results before they moved out of the installed package.
LEGACY_OUTPUT_DIR = Path(__file__).parent / "static" / "outputs"


def output_directory():
    configured = os.environ.get("QUICKLOOK_OUTPUT_DIR")
    if configured:
        return Path(configured).expanduser().resolve()
    data_home = os.environ.get("XDG_DATA_HOME", "")
    # The XDG spec says to ignore a relative XDG_DATA_HOME.
    base = Path(data_home) if os.path.isabs(data_home) else Path.home() / ".local" / "share"
    return (base / "quicklook" / "outputs").resolve()


def legacy_output_notice(active, legacy=LEGACY_OUTPUT_DIR):
    """Message pointing at results left in the old in-package directory, or None."""
    legacy, active = Path(legacy), Path(active)
    if not legacy.is_dir() or legacy.resolve() == active.resolve():
        return None
    if not any(legacy.glob("*.png")) and not (legacy / "jobs.db").exists():
        return None
    return (
        f"Earlier GUI results are in {legacy}, but this GUI now uses {active}. "
        f"To keep the gallery and job history, stop the GUI, copy that directory to a "
        f"writable location and set QUICKLOOK_OUTPUT_DIR to the copy."
    )
