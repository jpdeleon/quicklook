"""Choose a writable output directory for the GUI."""

import os
from pathlib import Path


def output_directory():
    configured = os.environ.get("QUICKLOOK_OUTPUT_DIR")
    if configured:
        return Path(configured).expanduser().resolve()
    data_home = os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share"
    return Path(data_home) / "quicklook" / "outputs"
