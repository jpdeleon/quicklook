"""Synthetic river-diagram example for docs/ttv-search.md (#42).

Usage: uv run scripts/plot_river_example.py  ->  docs/img/ttv-river.png
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import numpy as np  # noqa: E402

from quicklook.plot_river import plot_river_figure  # noqa: E402
from quicklook.ttv import fit_transit_times, trapezoid, ttv_statistics  # noqa: E402

PERIOD, T0, DURATION, DEPTH, N = 3.0, 1.0, 0.12, 2e-3, 18
OUT = Path(__file__).resolve().parent.parent / "docs" / "img" / "ttv-river.png"


def main():
    rng = np.random.default_rng(4)
    t = np.arange(0.0, T0 + (N - 0.5) * PERIOD, 10 / 1440)
    t = t[(t < 25.5) | (t > 28.5)]  # one orbit lost in a gap
    shifts = 0.05 * np.sin(2 * np.pi * np.arange(N) / 11)  # +-72 min
    f = 1 + rng.normal(0, 6e-4, t.size)
    for k, s in enumerate(shifts):
        f -= DEPTH * trapezoid(t, T0 + k * PERIOD + s, DURATION)
    times = fit_transit_times(t, f, PERIOD, T0, DURATION)
    fig = plot_river_figure(
        t, f, PERIOD, T0, DURATION, times, (), ttv_statistics(times), "Synthetic TTV"
    )
    fig.savefig(OUT, dpi=110, bbox_inches="tight")
    print(f"Saved: {OUT}")


if __name__ == "__main__":
    main()
