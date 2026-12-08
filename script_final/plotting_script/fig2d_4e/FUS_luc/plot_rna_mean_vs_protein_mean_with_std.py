#!/usr/bin/env python3
"""
plot_rna_mean_vs_protein_mean_with_std.py

Read:
  - combined_protein.tsv
  - combined_rna.tsv

NEW BEHAVIOR (requested):
- Do NOT align/merge per-replicate between protein and RNA.
- Instead, for each file independently:
    * optionally exclude day2
    * optionally collapse within replicate_keys (if provided)
    * aggregate across all remaining replicates for each cond_rna:
        mean and std of Mean

Then merge ONLY on cond_rna to make one point per RNA condition:
  x = protein_mean
  y = rna_mean
  xerr = protein_sd
  yerr = rna_sd

With no arguments it reads the FUS/luciferase watershed tables in
source_data/06_in vitro phase separation/ and writes the plot next to this
script. Every path can still be overridden, e.g.

python plot_rna_mean_vs_protein_mean_with_std.py \
  --protein_tsv <folder>/combined_protein.tsv \
  --rna_tsv <folder>/combined_rna.tsv \
  --out <folder>/rna_vs_protein_mean_errbars.pdf \
  --exclude_day2 \
  --replicate_keys source_file
"""

import argparse
import os
import re
import pandas as pd
import matplotlib.pyplot as plt


# Paths are relative to this script: <repo>/script_final/plotting_script/fig2d_4e/FUS_luc/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "..", ".."))
DATA_DIR = os.path.join(
    REPO_ROOT,
    "source_data",
    "06_in vitro phase separation",
    "FUS_luc_condensate",
    "analyzed morphology",
    "watershed",
)


RNA_ORDER = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]
CUSTOM_COLORS = [
    "#31a355",
    "#a1da9b",
    "#e5f5e0",
    "#999999",
    "#ccc9e2",
    "#756bb2",
    "#55278f",
]
COLOR_MAP = dict(zip(RNA_ORDER, CUSTOM_COLORS))


def read_table(path: str) -> pd.DataFrame:
    # Accept .tsv or .csv (tab is default)
    if path.lower().endswith(".csv"):
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def require_cols(df: pd.DataFrame, cols: list[str], name: str):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise SystemExit(
            f"[{name}] missing required columns: {missing}\nColumns: {list(df.columns)}"
        )


def normalize_cond_rna(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    df["cond_rna"] = df["cond_rna"].astype(str).str.strip()
    df = df[df["cond_rna"].str.lower() != "none"].copy()
    return df


def normalize_day(series: pd.Series) -> pd.Series:
    """
    Handle day being 2, "2", "day2", "Day 2", etc.
    Returns numeric day where possible, else NaN.
    """
    s = series.astype(str).str.strip().str.lower()
    s = s.str.replace(r"^day\s*", "", regex=True)
    return pd.to_numeric(s, errors="coerce")


def collapse_within_replicate(df: pd.DataFrame, rep_keys: list[str], mean_col: str) -> pd.DataFrame:
    """
    If rep_keys are provided, average multiple rows that belong to the same replicate.
    If not provided, return df unchanged.
    """
    if not rep_keys:
        return df
    # Normalize key dtypes to avoid accidental split (e.g., 1 vs "1")
    out = df.copy()
    for k in rep_keys:
        out[k] = out[k].astype(str).str.strip()
    out = (
        out.groupby(rep_keys + ["cond_rna"], dropna=False)[mean_col]
        .mean()
        .reset_index()
    )
    return out


def summarize_by_cond(df: pd.DataFrame, mean_col: str, prefix: str) -> pd.DataFrame:
    """
    One row per cond_rna with mean/sd/n across replicates (or rows if no rep_keys).
    """
    return (
        df.groupby("cond_rna", as_index=False)[mean_col]
        .agg(**{
            f"{prefix}_mean": "mean",
            f"{prefix}_sd": "std",
            f"n_{prefix}": "count",
        })
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--protein_tsv",
        default=os.path.join(DATA_DIR, "combined_protein.tsv"),
        help="combined_protein.tsv (default: FUS/luc watershed in source_data)",
    )
    ap.add_argument(
        "--rna_tsv",
        default=os.path.join(DATA_DIR, "combined_rna.tsv"),
        help="combined_rna.tsv (default: FUS/luc watershed in source_data)",
    )
    ap.add_argument(
        "--out",
        default=os.path.join(SCRIPT_DIR, "rna_vs_protein_mean_errbars.pdf"),
        help="Output plot path (.png/.pdf); default is next to this script",
    )
    ap.add_argument(
        "--exclude_day2",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Exclude rows where day == 2 (default: on, as used for the figure; "
             "pass --no-exclude_day2 to pool day 0 and day 2)",
    )
    ap.add_argument(
        "--replicate_keys",
        default="source_file,well,image_idx",
        help=(
            "Comma-separated keys defining one replicate measurement. "
            "Used ONLY to collapse multiple rows per replicate within each file. "
            "No cross-file alignment is performed. "
            "Set to empty string '' to skip replicate collapsing."
        ),
    )
    ap.add_argument("--fig_w", type=float, default=5.2)
    ap.add_argument("--fig_h", type=float, default=4.6)
    ap.add_argument("--ms", type=float, default=6.0, help="Marker size (points)")
    ap.add_argument("--eline", type=float, default=1.0, help="Error bar line width")
    ap.add_argument("--cap", type=float, default=2.5, help="Error bar cap size")
    ap.add_argument("--alpha", type=float, default=0.95)
    ap.add_argument("--title", help="Plot title")
    args = ap.parse_args()

    rep_keys = [k.strip() for k in args.replicate_keys.split(",") if k.strip()]

    prot = read_table(args.protein_tsv)
    rna = read_table(args.rna_tsv)

    # Require minimum columns
    base_cols = ["Mean", "cond_rna", "day"]
    require_cols(prot, base_cols, "protein")
    require_cols(rna, base_cols, "rna")

    # If rep_keys provided, require they exist (for collapsing only)
    if rep_keys:
        require_cols(prot, rep_keys, "protein")
        require_cols(rna, rep_keys, "rna")

    # Clean
    prot = normalize_cond_rna(prot)
    rna = normalize_cond_rna(rna)

    prot["Mean"] = pd.to_numeric(prot["Mean"], errors="coerce")
    rna["Mean"] = pd.to_numeric(rna["Mean"], errors="coerce")
    prot["day_num"] = normalize_day(prot["day"])
    rna["day_num"] = normalize_day(rna["day"])

    prot = prot.dropna(subset=["Mean", "cond_rna"]).copy()
    rna = rna.dropna(subset=["Mean", "cond_rna"]).copy()

    if args.exclude_day2:
        prot = prot[prot["day_num"] != 2].copy()
        rna = rna[rna["day_num"] != 2].copy()

    if prot.empty or rna.empty:
        raise SystemExit("No data left after filtering (check day column / filters).")

    # Optionally collapse within replicate keys (WITHIN each file only)
    prot2 = collapse_within_replicate(prot, rep_keys, "Mean").rename(columns={"Mean": "protein_mean_rep"})
    rna2 = collapse_within_replicate(rna, rep_keys, "Mean").rename(columns={"Mean": "rna_mean_rep"})

    # Summarize per cond_rna independently
    prot_sum = summarize_by_cond(prot2, "protein_mean_rep", "protein")
    rna_sum = summarize_by_cond(rna2, "rna_mean_rep", "rna")

    # Merge ONLY on cond_rna (one point per RNA condition)
    summary = pd.merge(rna_sum, prot_sum, on="cond_rna", how="inner")
    if summary.empty:
        raise SystemExit("No overlapping cond_rna values between RNA and protein tables after filtering.")

    # Order
    present = set(summary["cond_rna"])
    order = [r for r in RNA_ORDER if r in present] + sorted([r for r in present if r not in set(RNA_ORDER)])
    summary["cond_rna"] = pd.Categorical(summary["cond_rna"], categories=order, ordered=True)
    summary = summary.sort_values("cond_rna")

    # Plot
    plt.rcParams["pdf.use14corefonts"] = True
    fig, ax = plt.subplots(figsize=(args.fig_w, args.fig_h))
    
    for _, row in summary.iterrows():
        r = str(row["cond_rna"])
        x = float(row["protein_mean"])
        y = float(row["rna_mean"])
        xerr = float(row["protein_sd"]) if pd.notna(row["protein_sd"]) else 0.0
        yerr = float(row["rna_sd"]) if pd.notna(row["rna_sd"]) else 0.0
        c = COLOR_MAP.get(r, "#000000")

        ax.errorbar(
            x,
            y,
            xerr=xerr,
            yerr=yerr,
            fmt="o",
            markersize=args.ms,          # (ms also works; markersize is explicit)
            mfc=c,                       # marker face color (colored dots)
            mec="black",                 # marker edge color (black outline)
            mew=0.8,                     # marker edge width
            ecolor="black",              # error bar + caps color (black)
            elinewidth=args.eline,       # error bar line width
            capsize=args.cap,
            capthick=args.eline,         # cap line thickness
            alpha=args.alpha,
            label=f"{r} (n_rna={int(row['n_rna'])}, n_prot={int(row['n_protein'])})",
        )

    ax.set_xlabel("Protein mean (Mean)")
    ax.set_ylabel("RNA mean (Mean)")
    ax.set_title(args.title)
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.grid(False)
    ax.set_aspect(1.6, adjustable="box")

    plt.tight_layout()
    plt.savefig(args.out, dpi=300)
    print(f"[ok] wrote {args.out}")
    print(f"[info] replicate collapsing keys (within-file only): {rep_keys if rep_keys else 'NONE'}")
    print("[info] summary:")
    cols = ["cond_rna", "rna_mean", "rna_sd", "n_rna", "protein_mean", "protein_sd", "n_protein"]
    print(summary[cols].to_string(index=False))


if __name__ == "__main__":
    main()