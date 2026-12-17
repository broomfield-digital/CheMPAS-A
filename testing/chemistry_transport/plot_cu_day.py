#!/usr/bin/env python3
"""Plot the 24-hour C8 inventory differences from the verified profile CSV."""
import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from check_cu_day import BANDS

# NCAR palette used by CheMPAS-A's PBL gas plots. The two chemistries use
# independent initial conditions and their own transport-off denominators.
CHEMISTRY = {"lnox": ("LNOx", "#0A5DDA"), "chapman": ("Chapman/NOx", "#FF8C00")}
SUITES = {"nt": "New Tiedtke + YSU", "gf": "Grell–Freitas + MYNN-EDMF"}
TRACERS = {"N": "Nitrogen in NO and NO₂", "qO3": "Ozone"}


def read_profiles(path):
    result = {}
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            gas = row["tracer"]
            if int(row["hour"]) != 24 or gas not in TRACERS:
                continue
            scheme, chem = row["case"].split("-")
            key = (scheme, chem, gas)
            off = float(row["total_off"])
            bands = np.array([float(row[b]) for b in BANDS])
            if (key in result or not np.isfinite(bands).all() or not np.isfinite(off) or off <= 0 or
                    not np.isclose(off + bands.sum(), float(row["total_on"]), rtol=2.e-12, atol=0)):
                raise ValueError(f"invalid or repeated inventory for {key}")
            result[key] = 100 * bands / off
    if set(result) != {(s, c, g) for s in SUITES for c in CHEMISTRY for g in TRACERS}:
        raise ValueError("expected both tracers and chemistries in each physics suite")
    return result


def plot(values):
    fig, axes = plt.subplots(2, 2, figsize=(9, 8.7), sharex="col", sharey=True)
    fig.subplots_adjust(left=.108, right=.978, bottom=.113, top=.825, hspace=.30, wspace=.13)
    fig.suptitle("Vertical redistribution after 24 hours", fontsize=16, weight="bold", y=.977)
    fig.text(.5, .927, "Gas transport by the PBL and convection together   •   on minus off",
             fontsize=11, ha="center")
    y = np.arange(len(BANDS))
    for col, (gas, title) in enumerate(TRACERS.items()):
        limit = 1.09 * max(abs(values[s, c, gas]).max() for s in SUITES for c in CHEMISTRY)
        for r, (suite, name) in enumerate(SUITES.items()):
            ax = axes[r, col]
            for offset, (chem, (label, color)) in zip((.195, -.195), CHEMISTRY.items()):
                ax.barh(y + offset, values[suite, chem, gas], height=.37, color=color, label=label)
            ax.set_title(f"{name}\n{title}", fontsize=11, pad=7)
            ax.set_xlim(-limit, limit)
            ax.xaxis.set_major_locator(MaxNLocator(5, symmetric=True))
            ax.axvline(0, color="#011837", lw=.8)
            ax.set_axisbelow(True)
            ax.grid(axis="x", color="#DADFE7", lw=.6)
            ax.spines[["top", "left", "right"]].set_visible(False)
            ax.tick_params(axis="y", length=0, labelsize=8)
            ax.tick_params(axis="x", labelbottom=True, labelsize=9)
    axes[0, 0].set_yticks(y, [f"{i}–{i + 1}" for i in range(15)] + ["≥15"])
    axes[0, 0].set_ylim(-.62, y[-1] + .62)
    fig.supylabel("Height above ground (km)", fontsize=11, x=.016)
    fig.supxlabel("Change in each band (% of global transport-off inventory)", fontsize=11, y=.055)
    if all(np.max(np.abs(values[s, "chapman", "N"])) < 1.e-6 for s in SUITES):
        fig.text(.5, .022, "Chapman/NOx nitrogen changes are below 0.000001% in every band, too small to see here.",
                 fontsize=9, color="#58595B", ha="center")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(.5, .924), fontsize=10)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix != ".svg":
        parser.error("use a new SVG output path")
    with plt.rc_context({"svg.hashsalt": "chempas-c8", "svg.fonttype": "none"}):
        fig = plot(read_profiles(args.csv))
        fig.savefig(args.output, metadata={"Date": None, "Title": "Vertical redistribution after 24 hours"})
        plt.close(fig)
    # Matplotlib leaves spaces at line ends in multi-line SVG paths.
    lines = args.output.read_text(encoding="utf-8").splitlines()
    args.output.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
