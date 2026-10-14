"""Shared style for the figures of the paper: one font, one set of sizes, one palette.
ENSO phases: El Nino red, La Nina blue, Neutral gray.  Layers: first layer V1 orange, second layer V2 light blue.
Comparison lines (thresholds, feature sets) use purple and dark gray so that they are not confused with the ENSO phases.
Legends sit outside the axes."""

import matplotlib

RED, BLUE, GRAY = "#d62728", "#1f77b4", "#7f7f7f"  # El Nino, La Nina, Neutral
V1C, V2C = "#e67e22", "#7fb3d5"  # first and second layer
PURPLE, DARK = "#6a3d9a", "#333333"  # comparison series
DPI = 300


def apply_style():
    matplotlib.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.5,
            "axes.grid": False,
            "figure.dpi": 100,
        }
    )
