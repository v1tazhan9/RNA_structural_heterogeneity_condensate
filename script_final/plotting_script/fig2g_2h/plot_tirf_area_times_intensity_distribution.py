#!/usr/bin/env python3

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

"""
Distribution of TIRF puncta mean intensity x area by RNA.

Reads the combined per-puncta tables deposited with the source data:

  fig2g  50nM_all_conditions_combined.csv   (TrackMate spot statistics)
  fig2h  100nM_all_conditions_combined.csv  (ImageJ centroid intensities)

With no arguments both concentrations are plotted, each to its own PDF next to
this script. --csv / --out still accept a table prepared elsewhere.

Optional:
  --channel protein
  --channel RNA      (default; the 100nM table holds both channels)

Area comes from the 'area' column when present (100nM) and from pi * RADIUS^2
otherwise (50nM TrackMate).
"""

import os
import re

# Paths are relative to this script: <repo>/script_final/plotting_script/fig2g_2h/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
TIRF_DIR = os.path.join(REPO_ROOT, "source_data", "03_TIRF microscopy")

DATASETS = {
    "50nM": {
        "panel": "fig2g",
        "table": os.path.join(TIRF_DIR, "50nM_all_conditions_combined.csv"),
        # mean x (pi r^2) spans ~73-4,259 (median ~131)
        "xmin": 50.0,
        "xmax": 10000.0,
        "title": "TIRF 50nM Whi3 + 1nM CLN3",
    },
    "100nM": {
        "panel": "fig2h",
        "table": os.path.join(TIRF_DIR, "100nM_all_conditions_combined.csv"),
        # mean x area spans ~123-81,295 (median ~1,275)
        "xmin": 100.0,
        "xmax": 100000.0,
        "title": "TIRF 100nM Whi3 + 1nM CLN3",
    },
}

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ED_FASTA = os.path.join(REPO_ROOT, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

PREFERRED_ORDER = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]
CUSTOM_COLORS = ["#31a355", "#a1da9b", "#e5f5e0", "#999999", "#ccc9e2", "#756bb2", "#55278f"]


def load_ed_labels(fasta_path):
    """Parse '<construct>_ED<number>_<label>' headers into {ed_number: label}."""
    ed_to_label = {}
    labels = []
    with open(fasta_path) as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split()[0].split("_")
            if len(parts) < 3:
                continue
            match = re.search(r"ed[_-]?(\d+)", parts[-2], re.IGNORECASE)
            if not match:
                continue
            label = parts[-1].upper()
            ed_to_label[match.group(1)] = label
            if label not in labels:
                labels.append(label)

    if not ed_to_label:
        raise SystemExit(f"No '<construct>_ED<number>_<label>' headers in {fasta_path}")
    return ed_to_label, labels


ED_TO_LABEL, KNOWN_LABELS = load_ed_labels(ED_FASTA)

RNA_ORDER = [lab for lab in PREFERRED_ORDER if lab in KNOWN_LABELS]
RNA_ORDER += [lab for lab in KNOWN_LABELS if lab not in RNA_ORDER]
COLOR_MAP = dict(zip(RNA_ORDER, CUSTOM_COLORS))


def resolve_label(token):
    """Canonical short label for a token ('H2', 'wt', 'ed674', '674'), else None."""
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in KNOWN_LABELS:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ED_TO_LABEL.get(match.group(1))
    if token.isdigit():
        return ED_TO_LABEL.get(token)
    return None


def pick_intensity_column(df):
    candidates = [
        "intensity",
        "MEAN_INTENSITY",
        "Mean",
        "mean_intensity",
    ]
    for c in candidates:
        if c in df.columns:
            return c
    return None


def build_area_column(df):
    """
    Return a numeric area Series using the best available source:
      1) existing area column
      2) pi * RADIUS^2
      3) pi * (ESTIMATED_DIAMETER / 2)^2
    """
    area_candidates = ["area", "AREA", "Area"]
    for c in area_candidates:
        if c in df.columns:
            return pd.to_numeric(df[c], errors="coerce")

    if "RADIUS" in df.columns:
        r = pd.to_numeric(df["RADIUS"], errors="coerce")
        return np.pi * (r ** 2)

    if "radius" in df.columns:
        r = pd.to_numeric(df["radius"], errors="coerce")
        return np.pi * (r ** 2)

    if "ESTIMATED_DIAMETER" in df.columns:
        d = pd.to_numeric(df["ESTIMATED_DIAMETER"], errors="coerce")
        return np.pi * ((d / 2.0) ** 2)

    if "estimated_diameter" in df.columns:
        d = pd.to_numeric(df["estimated_diameter"], errors="coerce")
        return np.pi * ((d / 2.0) ** 2)

    return None


def main():
    parser = argparse.ArgumentParser(
        description="Plot histogram distribution of area × mean intensity by RNA type."
    )
    parser.add_argument(
        "--dataset",
        choices=sorted(DATASETS) + ["both"],
        default="both",
        help="Which Whi3 concentration to plot (fig2g = 50nM, fig2h = 100nM)",
    )
    parser.add_argument(
        "--csv",
        default=None,
        help="A table with condition + intensity, and either area or radius",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Output PDF/PNG path (single dataset or --csv only)",
    )
    parser.add_argument(
        "--out_dir",
        default=SCRIPT_DIR,
        help="Folder for outputs; default is next to this script",
    )
    parser.add_argument(
        "--channel",
        choices=["protein", "RNA", "all"],
        default="RNA",
        help="Filter on the channel column when present. Default: RNA.",
    )
    parser.add_argument(
        "--min-intensity",
        type=float,
        default=None,
        help="Optional minimum mean intensity filter applied before computing intensity × area",
    )
    parser.add_argument(
        "--xmin",
        type=float,
        default=None,
        help="Lower x-limit for intensity × area",
    )
    parser.add_argument(
        "--xmax",
        type=float,
        default=None,
        help="Upper x-limit for intensity × area",
    )
    parser.add_argument(
        "--bins",
        type=int,
        default=40,
        help="Number of histogram bins",
    )
    parser.add_argument(
        "--logx",
        action="store_true",
        help="Use log-spaced bins and log x-axis",
    )
    parser.add_argument(
        "--linewidth",
        type=float,
        default=2.0,
        help="Histogram line width",
    )
    parser.add_argument(
        "--alpha",
        type=float,
        default=1.0,
        help="Histogram line alpha",
    )
    parser.add_argument(
        "--histtype",
        choices=["step", "stepfilled"],
        default="step",
        help="Histogram style",
    )
    parser.add_argument(
        "--fill-alpha",
        type=float,
        default=0.18,
        help="Fill alpha when using stepfilled",
    )
    parser.add_argument(
        "--density",
        action="store_true",
        help="Normalize each histogram to density instead of raw counts",
    )
    args = parser.parse_args()

    args = parser.parse_args()

    jobs = []
    if args.csv:
        jobs.append((pd.read_csv(args.csv),
                     args.out or os.path.join(args.out_dir, "tirf_intensity_x_area.pdf"),
                     os.path.basename(args.csv),
                     args.xmin if args.xmin is not None else 100.0,
                     args.xmax if args.xmax is not None else 100000.0))
    else:
        names = sorted(DATASETS) if args.dataset == "both" else [args.dataset]
        for name in names:
            spec = DATASETS[name]
            table = spec["table"]
            if not os.path.isfile(table):
                print(f"[warn] missing {table}; skipping {name}")
                continue
            print(f"\n=== {name} ({spec['panel']}) ===")
            print(f"input : {table}")
            df = pd.read_csv(table)
            print(f"puncta: {len(df)}")
            out = args.out if (args.out and len(names) == 1) else os.path.join(
                args.out_dir, f"{spec['panel']}_{name}_intensity_x_area.pdf")
            jobs.append((df, out, spec["title"],
                         args.xmin if args.xmin is not None else spec["xmin"],
                         args.xmax if args.xmax is not None else spec["xmax"]))

    if not jobs:
        raise SystemExit("No input tables found.")

    for df, out, title, xmin, xmax in jobs:
        run_one(df, out, title, args, xmin, xmax)


def run_one(df, out_path, dataset_title, args, xmin, xmax):

    if "condition" not in df.columns:
        raise ValueError(
            f"Missing required column: 'condition'. Found columns: {list(df.columns)}"
        )

    intensity_col = pick_intensity_column(df)
    if intensity_col is None:
        raise ValueError(
            "Could not find an intensity column. "
            f"Looked for intensity / MEAN_INTENSITY / Mean / mean_intensity. "
            f"Found columns: {list(df.columns)}"
        )

    area_series = build_area_column(df)
    if area_series is None:
        raise ValueError(
            "Could not find area information. "
            "Need one of: area, Area, AREA, RADIUS, radius, ESTIMATED_DIAMETER, estimated_diameter."
        )

    df = df.copy()
    df["intensity_plot"] = pd.to_numeric(df[intensity_col], errors="coerce")
    df["area_plot"] = pd.to_numeric(area_series, errors="coerce")

    if args.channel != "all" and "channel" in df.columns:
        df = df[df["channel"] == args.channel].copy()

    # The combined tables name RNAs by ED number (ed674); resolve to L1..H3/WT
    df["condition"] = df["condition"].map(resolve_label)
    unknown = int(df["condition"].isna().sum())
    if unknown:
        print(f"[warn] dropping {unknown} row(s) naming no known RNA")
    df = df[df["condition"].isin(RNA_ORDER)].copy()
    df = df.dropna(subset=["condition", "intensity_plot", "area_plot"]).copy()
    df = df[(df["intensity_plot"] > 0) & (df["area_plot"] > 0)].copy()

    if args.min_intensity is not None:
        df = df[df["intensity_plot"] >= args.min_intensity].copy()

    if df.empty:
        raise ValueError("No rows remain after filtering and numeric conversion.")

    df["intensity_x_area"] = df["intensity_plot"] * df["area_plot"]
    df = df[df["intensity_x_area"] > 0].copy()

    df = df[
        (df["intensity_x_area"] >= xmin) & (df["intensity_x_area"] <= xmax)
    ].copy()

    if df.empty:
        raise ValueError("No rows remain within the requested x-range.")

    fig, ax = plt.subplots(figsize=(7.6, 4.8))

    if args.logx:
        if xmin <= 0:
            raise ValueError("--xmin must be > 0 when using --logx")
        bins = np.logspace(np.log10(xmin), np.log10(xmax), args.bins)
    else:
        bins = np.linspace(xmin, xmax, args.bins)

    for cond in RNA_ORDER:
        sub = df[df["condition"] == cond]
        if sub.empty:
            continue

        vals = sub["intensity_x_area"].to_numpy()
        if len(vals) < 1:
            continue

        if args.histtype == "step":
            ax.hist(
                vals,
                bins=bins,
                density=args.density,
                histtype="step",
                linewidth=args.linewidth,
                color=COLOR_MAP[cond],
                alpha=args.alpha,
                label=cond,
            )
        else:
            ax.hist(
                vals,
                bins=bins,
                density=args.density,
                histtype="stepfilled",
                linewidth=args.linewidth,
                edgecolor=COLOR_MAP[cond],
                facecolor=COLOR_MAP[cond],
                alpha=args.fill_alpha,
                label=cond,
            )

    if args.logx:
        ax.set_xscale("log")

    ax.set_xlim(xmin, xmax)
    ax.set_xlabel("Mean intensity × area")
    ax.set_ylabel("PDF" if args.density else "Count")

    title = f"{dataset_title} mean intensity x area distribution"
    title += " (log x)" if args.logx else " (linear x)"
    if args.min_intensity is not None:
        title += f"\nmean intensity ≥ {args.min_intensity:g}"
    if args.channel != "all":
        title += f"\nchannel = {args.channel}"
    ax.set_title(title)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(
        frameon=False,
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
    )

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)

    print(f"Using intensity column: {intensity_col}")
    if args.min_intensity is not None:
        print(f"Applied minimum mean intensity filter: {args.min_intensity}")
    print(f"Saved plot to: {out_path}")


if __name__ == "__main__":
    main()