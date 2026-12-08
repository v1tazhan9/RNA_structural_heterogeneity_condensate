#!/usr/bin/env python3
"""
plot_rna_mean_vs_protein_mean_topN_area.py

For each cond_rna:
- use combined_area.tsv to identify the top N largest objects by Area
- match those rows to combined_protein.tsv and combined_rna.tsv
- compute mean/sd/n from the matched per-row Mean values
- plot one point per RNA condition

IMPORTANT:
Matching between area/value tables is done by:
  source_base, well, day, image_idx, cond_rna, object_order

where source_base is source_file with suffixes like:
  _protein.tsv, _rna.tsv, _area.tsv
removed before matching.

This assumes the combined area/protein/rna tables preserve the same
object order within each image/group.

With no arguments it reads the FUS/luciferase watershed tables in
source_data/06_in vitro phase separation/ and writes the plot next to this
script. Every path can still be overridden, e.g.

python plot_rna_mean_vs_protein_mean_top_n.py \
  --protein_tsv <folder>/combined_protein.tsv \
  --rna_tsv <folder>/combined_rna.tsv \
  --area_tsv <folder>/combined_area.tsv \
  --top_n 50 \
  --out <folder>/rna_vs_protein_top50area.pdf \
  --exclude_day2 --ms 10

NOTE: because this script matches area to protein/RNA by object order, it is
only valid for datasets whose channels were segmented together. It suits the
FUS/luc watershed tables; it is NOT valid for the Whi3/CLN3 condensate data,
where the protein and RNA channels were segmented independently.
"""

import argparse
import os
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

RAW_KEYS = ["source_file", "well", "day", "image_idx", "cond_rna"]
MATCH_KEYS = ["source_base", "well", "day", "image_idx", "cond_rna"]


def read_table(path: str) -> pd.DataFrame:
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
    out = df.copy()
    out["cond_rna"] = out["cond_rna"].astype(str).str.strip()
    out = out[out["cond_rna"].str.lower() != "none"].copy()
    return out


def normalize_day(series: pd.Series) -> pd.Series:
    s = series.astype(str).str.strip().str.lower()
    s = s.str.replace(r"^day\s*", "", regex=True)
    return pd.to_numeric(s, errors="coerce")


def normalize_source_file_base(series: pd.Series) -> pd.Series:
    s = series.astype(str).str.strip()
    s = s.str.replace(r"_(protein|rna|area)\.(tsv|csv)$", "", regex=True)
    return s


def normalize_keys(df: pd.DataFrame, keys: list[str]) -> pd.DataFrame:
    out = df.copy()
    for k in keys:
        out[k] = out[k].astype(str).str.strip()
    return out


def add_object_order(df: pd.DataFrame, group_keys: list[str]) -> pd.DataFrame:
    """
    Add object_order within each image/group using original row order.
    """
    out = df.copy().reset_index(drop=True)
    out = normalize_keys(out, group_keys)
    out["_orig_row"] = range(len(out))
    out = out.sort_values("_orig_row").copy()
    out["object_order"] = out.groupby(group_keys, dropna=False).cumcount()
    return out.drop(columns=["_orig_row"])


def select_top_n_area(area_df: pd.DataFrame, top_n: int) -> pd.DataFrame:
    """
    For each cond_rna, keep top N rows by Area.
    """
    chunks = []
    for rna in sorted(area_df["cond_rna"].dropna().unique()):
        sub = area_df[area_df["cond_rna"] == rna].copy()
        sub = sub.sort_values("Area", ascending=False).head(top_n)
        chunks.append(sub)
    if not chunks:
        return area_df.iloc[0:0].copy()
    return pd.concat(chunks, ignore_index=True)


def subset_by_selected_objects(value_df: pd.DataFrame, selected_area_df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep only value rows matching the selected area rows.
    """
    keep_cols = MATCH_KEYS + ["object_order"]
    selected = selected_area_df[keep_cols].drop_duplicates().copy()

    out = value_df.merge(
        selected,
        on=keep_cols,
        how="inner",
    ).copy()
    return out


def summarize_by_cond(df: pd.DataFrame, mean_col: str, prefix: str) -> pd.DataFrame:
    out = (
        df.groupby("cond_rna", as_index=False)[mean_col]
        .agg(**{
            f"{prefix}_mean": "mean",
            f"{prefix}_sd": "std",
            f"n_{prefix}": "count",
        })
    )
    return out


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
        "--area_tsv",
        default=os.path.join(DATA_DIR, "combined_area.tsv"),
        help="combined_area.tsv (default: FUS/luc watershed in source_data)",
    )
    ap.add_argument("--top_n", type=int, default=50, help="Top N largest area objects per cond_rna")
    ap.add_argument(
        "--out",
        default=os.path.join(SCRIPT_DIR, "rna_vs_protein_top50area.pdf"),
        help="Output plot path (.png/.pdf); default is next to this script",
    )
    ap.add_argument(
        "--exclude_day2",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Exclude rows where day == 2 (default: on, as used for the figure; "
             "pass --no-exclude_day2 to pool day 0 and day 2)",
    )
    ap.add_argument("--fig_w", type=float, default=5.2)
    ap.add_argument("--fig_h", type=float, default=4.6)
    ap.add_argument("--ms", type=float, default=6.0)
    ap.add_argument("--eline", type=float, default=1.0)
    ap.add_argument("--cap", type=float, default=2.5)
    ap.add_argument("--alpha", type=float, default=0.95)
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    prot = read_table(args.protein_tsv)
    rna = read_table(args.rna_tsv)
    area = read_table(args.area_tsv)

    require_cols(prot, RAW_KEYS + ["Mean"], "protein")
    require_cols(rna, RAW_KEYS + ["Mean"], "rna")
    require_cols(area, RAW_KEYS + ["Area"], "area")

    prot = normalize_cond_rna(prot)
    rna = normalize_cond_rna(rna)
    area = normalize_cond_rna(area)

    prot["Mean"] = pd.to_numeric(prot["Mean"], errors="coerce")
    rna["Mean"] = pd.to_numeric(rna["Mean"], errors="coerce")
    area["Area"] = pd.to_numeric(area["Area"], errors="coerce")

    prot["day_num"] = normalize_day(prot["day"])
    rna["day_num"] = normalize_day(rna["day"])
    area["day_num"] = normalize_day(area["day"])

    prot = prot.dropna(subset=["Mean", "cond_rna"]).copy()
    rna = rna.dropna(subset=["Mean", "cond_rna"]).copy()
    area = area.dropna(subset=["Area", "cond_rna"]).copy()

    if args.exclude_day2:
        prot = prot[prot["day_num"] != 2].copy()
        rna = rna[rna["day_num"] != 2].copy()
        area = area[area["day_num"] != 2].copy()

    if prot.empty or rna.empty or area.empty:
        raise SystemExit("No data left after filtering.")

    # Normalize source_file so area/protein/rna versions of the same image can match
    prot["source_base"] = normalize_source_file_base(prot["source_file"])
    rna["source_base"] = normalize_source_file_base(rna["source_file"])
    area["source_base"] = normalize_source_file_base(area["source_file"])

    # Helpful debug print
    print("[debug] first few normalized protein source_base values:")
    print(prot["source_base"].drop_duplicates().head().to_string(index=False))
    print("[debug] first few normalized area source_base values:")
    print(area["source_base"].drop_duplicates().head().to_string(index=False))

    prot = add_object_order(prot, MATCH_KEYS)
    rna = add_object_order(rna, MATCH_KEYS)
    area = add_object_order(area, MATCH_KEYS)

    area_top = select_top_n_area(area, args.top_n)

    prot_sel = subset_by_selected_objects(prot, area_top)
    rna_sel = subset_by_selected_objects(rna, area_top)

    if prot_sel.empty or rna_sel.empty:
        raise SystemExit(
            "No matched rows left after top-N area selection. "
            "source_base matching was applied, so the next likely issue is row ordering "
            "within each image differing between files."
        )

    prot_sum = summarize_by_cond(prot_sel, "Mean", "protein")
    rna_sum = summarize_by_cond(rna_sel, "Mean", "rna")

    summary = pd.merge(rna_sum, prot_sum, on="cond_rna", how="inner")
    if summary.empty:
        raise SystemExit("No overlapping cond_rna values after filtering.")

    present = set(summary["cond_rna"])
    order = [r for r in RNA_ORDER if r in present] + sorted(
        [r for r in present if r not in set(RNA_ORDER)]
    )
    summary["cond_rna"] = pd.Categorical(summary["cond_rna"], categories=order, ordered=True)
    summary = summary.sort_values("cond_rna")

    print("[info] selected top-area rows per RNA:")
    for rna_name in order:
        n_area = int((area_top["cond_rna"] == rna_name).sum())
        if n_area > 0:
            print(f"  {rna_name}: {n_area}")

    print("\n[info] matched rows after selection:")
    for rna_name in order:
        n_prot = int((prot_sel["cond_rna"] == rna_name).sum())
        n_rna = int((rna_sel["cond_rna"] == rna_name).sum())
        if n_prot > 0 or n_rna > 0:
            print(f"  {rna_name}: protein={n_prot}, rna={n_rna}")

    print("\n[info] summary:")
    cols = ["cond_rna", "rna_mean", "rna_sd", "n_rna", "protein_mean", "protein_sd", "n_protein"]
    print(summary[cols].to_string(index=False))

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
            markersize=args.ms,
            mfc=c,
            mec="black",
            mew=0.8,
            ecolor="black",
            elinewidth=args.eline,
            capsize=args.cap,
            capthick=args.eline,
            alpha=args.alpha,
            label=f"{r} (n={int(row['n_rna'])})",
        )

    ax.set_xlabel("Protein mean (top-area selected rows)")
    ax.set_ylabel("RNA mean (top-area selected rows)")
    if args.title:
        ax.set_title(args.title)
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")
    ax.grid(False)
    ax.set_aspect(1.6, adjustable="box")

    plt.tight_layout()
    plt.savefig(args.out, dpi=300)
    print(f"\n[ok] wrote {args.out}")


if __name__ == "__main__":
    main()