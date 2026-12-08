#!/usr/bin/env python3
"""Grouped bar graph of luciferase signal by condition and RNA.

Reads source_data/11_luciferase_assay/luciferase_assay.txt, one row per
RNA x condition x replicate:

    RNA,Condition,Replicate,Luminescence
    H1,Luc TEV FUS,1,268000

The luciferase constructs are named by their short labels only (L1..H3, WT);
unlike the CLN3 data there is no ED-number mapping involved here.
"""

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Paths are relative to this script: <repo>/script_final/plotting_script/fig4g/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
DEFAULT_DATA = os.path.join(
    REPO_ROOT, "source_data", "11_luciferase_assay", "luciferase_assay.txt"
)

# -----------------------------
# USER OPTIONS
# -----------------------------
# Plot order; any RNA present in the data but not listed is appended after.
RNA_ORDER = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]

# Shared palette, keyed by label (no ED numbers anywhere in this figure)
COLOR_MAP = {
    "L1": "#31a355",
    "L2": "#a1da9b",
    "L3": "#e5f5e0",
    "WT": "#999999",
    "H1": "#ccc9e2",
    "H2": "#756bb2",
    "H3": "#55278f",
}
DEFAULT_COLOR = "#bbbbbb"

CONDITION_ORDER = ["Luc TEV FUS", "Luc TeV", "Luc Fus", "Luc"]

Y_LABEL = "Signal"
TITLE = "Grouped bar graph by condition and RNA"


def normalize_condition(series):
    """Fold spelling variants of the condition names onto one form."""
    cleaned = series.astype(str).str.strip()
    lookup = {c.lower(): c for c in CONDITION_ORDER}
    return cleaned.map(lambda v: lookup.get(v.lower(), v))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", default=DEFAULT_DATA, help="luciferase_assay.txt")
    ap.add_argument("--error_bar", choices=["std", "sem"], default="sem",
                    help="Error bar type (default: sem)")
    ap.add_argument("--out", default=None,
                    help="Output PDF; default is next to this script")
    ap.add_argument("--summary_csv", default=None,
                    help="Optional path to also write the summary table")
    args = ap.parse_args()

    out_pdf = args.out or os.path.join(
        SCRIPT_DIR, f"luciferase_translation_all_condition_{args.error_bar}.pdf"
    )

    # -----------------------------
    # Load
    # -----------------------------
    df = pd.read_csv(args.data)
    required = {"RNA", "Condition", "Replicate", "Luminescence"}
    missing = required - set(df.columns)
    if missing:
        raise SystemExit(f"{args.data} is missing columns: {sorted(missing)}")

    df["RNA"] = df["RNA"].astype(str).str.strip()
    df["Condition"] = normalize_condition(df["Condition"])
    df["Luminescence"] = pd.to_numeric(df["Luminescence"], errors="coerce")
    df = df.dropna(subset=["Luminescence"])

    rnas = [r for r in RNA_ORDER if r in set(df["RNA"])]
    rnas += sorted(set(df["RNA"]) - set(RNA_ORDER))
    absent = [r for r in RNA_ORDER if r not in set(df["RNA"])]
    if absent:
        print(f"[note] not in this assay, so absent from the figure: {', '.join(absent)}")

    conditions = [c for c in CONDITION_ORDER if c in set(df["Condition"])]
    conditions += sorted(set(df["Condition"]) - set(CONDITION_ORDER))

    # -----------------------------
    # Mean and error across replicates
    # -----------------------------
    grouped = df.groupby(["RNA", "Condition"])["Luminescence"]
    summary = grouped.agg(N="count", Mean="mean").reset_index()
    summary["Std"] = grouped.std(ddof=1).values
    summary["Std"] = summary["Std"].fillna(0.0)
    summary["SEM"] = summary["Std"] / np.sqrt(summary["N"].clip(lower=1))
    summary["Error"] = summary["Std"] if args.error_bar == "std" else summary["SEM"]

    # -----------------------------
    # Plot
    # -----------------------------
    x = np.arange(len(conditions))
    n_rnas = len(rnas)
    bar_width = 0.8 / max(n_rnas, 1)

    fig_width = max(8, 1.6 * len(conditions) + 0.5 * n_rnas)
    fig, ax = plt.subplots(figsize=(fig_width, 6))

    for i, rna in enumerate(rnas):
        sub = (
            summary[summary["RNA"] == rna]
            .set_index("Condition")
            .reindex(conditions)
        )
        offset = (i - (n_rnas - 1) / 2) * bar_width
        ax.bar(
            x + offset,
            sub["Mean"],
            width=bar_width,
            yerr=sub["Error"],
            capsize=4,
            label=rna,
            color=COLOR_MAP.get(rna, DEFAULT_COLOR),
            edgecolor="black",
            linewidth=0.8,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(conditions, rotation=0)
    ax.set_ylabel(Y_LABEL)
    ax.set_xlabel("Condition")
    ax.set_title(f"{TITLE} ({args.error_bar.upper()})")
    ax.legend(title="RNA", frameon=False)

    fig.tight_layout()
    plt.rcParams["pdf.use14corefonts"] = True
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved plot to: {out_pdf}")

    # -----------------------------
    # Summary table
    # -----------------------------
    summary["RNA"] = pd.Categorical(summary["RNA"], categories=rnas, ordered=True)
    summary["Condition"] = pd.Categorical(summary["Condition"], categories=conditions, ordered=True)
    summary = summary.sort_values(["RNA", "Condition"])

    print("\nSummary table:")
    print(summary[["RNA", "Condition", "N", "Mean", "Std", "SEM"]].to_string(index=False))

    if args.summary_csv:
        summary.to_csv(args.summary_csv, index=False)
        print(f"Saved summary to: {args.summary_csv}")


if __name__ == "__main__":
    main()
