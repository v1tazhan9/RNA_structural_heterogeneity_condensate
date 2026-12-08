#!/usr/bin/env python3
"""
plot_rna_mean_vs_protein_mean_top_n.py  (Whi3 / CLN3 condensates)

Companion to the FUS_luc script of the same name, for the Whi3/CLN3 data.

Reads the per-droplet table
  source_data/06_in vitro phase separation/Whi3_CLN3_condensate/phase_separation_droplets.csv
which was built from the ImageJ outputs as follows (see export_droplet_table.py):

  - droplet area + centroid from output1/*_areas-centroids.csv (post-watershed)
  - protein and RNA dense-phase mean intensities from output2/, matched to each
    droplet by NEAREST CENTROID, because the two channels were segmented
    independently and their row orders do not correspond
  - RNA intensity divided by the per-construct labeling efficiency
  - circularity from output4/*_morphology.csv, matched by area

For each construct within a condition this script then:
  - ranks droplets by radius (= sqrt(area/pi)), pooled over all images
  - keeps the top N (default 50) using the cutoff rule of phase_diagrams.py:
    the smallest radius r with count(radius > r) <= N, keeping radius > r
  - computes mean and SD (ddof=1) of protein and RNA intensity over them
  - plots one point per construct: x = protein mean, y = RNA mean, bars = SD

One figure is written per condition. With no arguments it reads the table in
source_data/ and writes the plots next to this script.

NOTE on the difference from the FUS_luc script: there, protein/RNA/area live in
three tables matched by object order. Here, the channels cannot be matched by
order, so the nearest-centroid matching is already baked into the droplet table
and this script only selects and summarizes.
"""

import argparse
import os
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# Paths are relative to this script:
# <repo>/script_final/plotting_script/fig2d_4e/Whi3_CLN3/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", "..", ".."))
DEFAULT_TABLE = os.path.join(
    REPO_ROOT,
    "source_data",
    "06_in vitro phase separation",
    "Whi3_CLN3_condensate",
    "phase_separation_droplets.csv",
)

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ED_FASTA = os.path.join(REPO_ROOT, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

PREFERRED_ORDER = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]

CUSTOM_COLORS = [
    "#31a355",
    "#a1da9b",
    "#e5f5e0",
    "#999999",
    "#ccc9e2",
    "#756bb2",
    "#55278f",
]
DEFAULT_COLOR = "#BBBBBB"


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
            number = match.group(1)
            ed_to_label[number] = label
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
    """Canonical short label for a token ('H2', 'ed674', '674'), else None."""
    if token is None or (isinstance(token, float) and np.isnan(token)):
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


def require_cols(df, cols, name):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise SystemExit(
            f"[{name}] missing required columns: {missing}\nColumns: {list(df.columns)}"
        )


def top_n_mask(radii, top_n):
    """Cutoff rule from phase_diagrams.py.

    Find the smallest radius r in the sorted radii such that at most top_n
    droplets are strictly larger, then keep those strictly larger than r.
    Ties at the cutoff mean slightly fewer than top_n may be kept.
    """
    radii = np.asarray(radii, dtype=float)
    cutoff = 0.0
    for candidate in np.sort(radii):
        if np.sum(radii > candidate) <= top_n:
            cutoff = candidate
            break
    return radii > cutoff


def summarize(df, top_n, radius_col, protein_col, rna_col):
    """One row per construct: mean/SD/n of protein and RNA over the top-N droplets."""
    rows = []
    for label, sub in df.groupby("rna_label", observed=True):
        keep = top_n_mask(sub[radius_col].to_numpy(float), top_n)
        sel = sub[keep]
        if sel.empty:
            continue
        protein = sel[protein_col].to_numpy(float)
        rna = sel[rna_col].to_numpy(float)
        rows.append(
            {
                "rna_label": label,
                "protein_mean": float(np.mean(protein)),
                "protein_sd": float(np.std(protein, ddof=1)) if protein.size > 1 else np.nan,
                "n_protein": int(protein.size),
                "rna_mean": float(np.mean(rna)),
                "rna_sd": float(np.std(rna, ddof=1)) if rna.size > 1 else np.nan,
                "n_rna": int(rna.size),
                "area_cutoff_um2": float(sel["area_um2"].min()),
            }
        )
    return pd.DataFrame(rows)


def make_plot(summary, out_path, args, title):
    present = set(summary["rna_label"])
    order = [r for r in RNA_ORDER if r in present] + sorted(present - set(RNA_ORDER))
    summary["rna_label"] = pd.Categorical(summary["rna_label"], categories=order, ordered=True)
    summary = summary.sort_values("rna_label")

    plt.rcParams["pdf.use14corefonts"] = True
    fig, ax = plt.subplots(figsize=(args.fig_w, args.fig_h))

    for _, row in summary.iterrows():
        label = str(row["rna_label"])
        ax.errorbar(
            float(row["protein_mean"]),
            float(row["rna_mean"]),
            xerr=float(row["protein_sd"]) if pd.notna(row["protein_sd"]) else 0.0,
            yerr=float(row["rna_sd"]) if pd.notna(row["rna_sd"]) else 0.0,
            fmt="o",
            markersize=args.ms,
            mfc=COLOR_MAP.get(label, DEFAULT_COLOR),
            mec="black",
            mew=0.8,
            ecolor="black",
            elinewidth=args.eline,
            capsize=args.cap,
            capthick=args.eline,
            alpha=args.alpha,
            label=f"{label} (n={int(row['n_rna'])})",
        )

    ax.set_xlabel("Whi3 centroid intensity (top-area droplets)")
    ax.set_ylabel("CLN3 centroid intensity (top-area droplets)")
    ax.set_title(args.title if args.title else title)
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[ok] wrote {out_path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--table",
        default=DEFAULT_TABLE,
        help="phase_separation_droplets.csv (default: the table in source_data)",
    )
    ap.add_argument("--top_n", type=int, default=50, help="Top N largest droplets per construct")
    ap.add_argument(
        "--condition",
        default=None,
        help="Plot only this condition (default: one figure per condition in the table)",
    )
    ap.add_argument(
        "--out_dir",
        default=SCRIPT_DIR,
        help="Folder for the output PDFs; default is next to this script",
    )
    ap.add_argument(
        "--use_stored_top50",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="Use the table's in_phase_diagram_top50 column instead of recomputing "
             "the top-N selection (only valid when --top_n is 50)",
    )
    ap.add_argument("--fig_w", type=float, default=5.2)
    ap.add_argument("--fig_h", type=float, default=4.6)
    ap.add_argument("--ms", type=float, default=6.0)
    ap.add_argument("--eline", type=float, default=1.0)
    ap.add_argument("--cap", type=float, default=2.5)
    ap.add_argument("--alpha", type=float, default=0.95)
    ap.add_argument("--title", default=None)
    args = ap.parse_args()

    df = pd.read_csv(args.table)
    require_cols(
        df,
        ["condition", "construct_label", "radius_um", "area_um2",
         "protein_intensity", "rna_intensity"],
        "droplet table",
    )

    # Canonical labels from the FASTA; construct_label already holds L1..H3/WT,
    # but resolve it so an ED-numbered table works too.
    df["rna_label"] = df["construct_label"].map(resolve_label)
    unknown = int(df["rna_label"].isna().sum())
    if unknown:
        print(f"[warn] dropping {unknown} row(s) naming no known RNA")
        df = df.dropna(subset=["rna_label"])

    for col in ["radius_um", "area_um2", "protein_intensity", "rna_intensity"]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["radius_um", "protein_intensity", "rna_intensity"])

    conditions = [args.condition] if args.condition else sorted(df["condition"].unique())

    for condition in conditions:
        sub = df[df["condition"] == condition]
        if sub.empty:
            print(f"[warn] no rows for condition {condition!r}; skipping")
            continue

        print(f"\n=== {condition} ===")
        print(f"droplets in table: {len(sub)}")

        if args.use_stored_top50:
            if args.top_n != 50:
                raise SystemExit("--use_stored_top50 is only valid with --top_n 50")
            require_cols(sub, ["in_phase_diagram_top50"], "droplet table")
            sel = sub[sub["in_phase_diagram_top50"].astype(bool)]
            summary = (
                sel.groupby("rna_label", observed=True)
                .apply(
                    lambda g: pd.Series(
                        {
                            "protein_mean": g["protein_intensity"].mean(),
                            "protein_sd": g["protein_intensity"].std(ddof=1),
                            "n_protein": len(g),
                            "rna_mean": g["rna_intensity"].mean(),
                            "rna_sd": g["rna_intensity"].std(ddof=1),
                            "n_rna": len(g),
                            "area_cutoff_um2": g["area_um2"].min(),
                        }
                    ),
                    include_groups=False,
                )
                .reset_index()
            )
        else:
            summary = summarize(sub, args.top_n, "radius_um", "protein_intensity", "rna_intensity")

            # Cross-check against the selection stored in the table
            if "in_phase_diagram_top50" in sub.columns and args.top_n == 50:
                recomputed = sum(
                    int(top_n_mask(g["radius_um"].to_numpy(float), args.top_n).sum())
                    for _, g in sub.groupby("rna_label", observed=True)
                )
                stored = int(sub["in_phase_diagram_top50"].astype(bool).sum())
                flag = "match" if recomputed == stored else "DIFFER"
                print(f"top-50 selection: recomputed {recomputed}, stored {stored} ({flag})")

        if summary.empty:
            print("[warn] nothing selected; skipping")
            continue

        order = [r for r in RNA_ORDER if r in set(summary["rna_label"])]
        print("\n[info] summary:")
        cols = ["rna_label", "rna_mean", "rna_sd", "n_rna",
                "protein_mean", "protein_sd", "n_protein"]
        print(
            summary.set_index("rna_label").loc[order].reset_index()[cols].to_string(index=False)
        )

        slug = re.sub(r"[^0-9A-Za-z]+", "_", condition).strip("_")
        out_path = os.path.join(args.out_dir, f"rna_vs_protein_top{args.top_n}area_{slug}.pdf")
        make_plot(summary, out_path, args, title=condition)


if __name__ == "__main__":
    main()
