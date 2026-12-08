#!/usr/bin/env python3
"""
plot_circ_vs_area.py

Scatter of droplet circularity against area, coloured by RNA.

Two input shapes are supported, because the two experiments were analysed with
different ImageJ pipelines:

  "dir"      a folder of <rna>-<replicate>_morphology.csv files, with the RNA
             in the filename (Whi3/CLN3, analyzed morphology/output4)
  "combined" a single combined_area.tsv carrying Area, Circ. and a cond_rna
             column (FUS/luciferase, analyzed morphology/nowatershed)

With no arguments both datasets are plotted, each to its own PDF next to this
script. Use --dataset to pick one, or --indir / --combined to point elsewhere.

Note on watershed: the FUS default is the *nowatershed* folder. Watershed
splits touching droplets, which changes their outlines and therefore their
circularity, so the un-split segmentation is the right input for a morphology
figure.
"""

import argparse
import os
import re
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# Paths are relative to this script: <repo>/script_final/plotting_script/fig2e_4f/
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, "..", "..", ".."))
PS_DIR = os.path.join(REPO_ROOT, "source_data", "06_in vitro phase separation")

DATASETS = {
    "Whi3": {
        "mode": "dir",
        "path": os.path.join(
            PS_DIR, "Whi3_CLN3_condensate", "analyzed morphology", "output4"
        ),
        "title": "Whi3 / CLN3 condensates",
    },
    "FUS": {
        "mode": "combined",
        "path": os.path.join(
            PS_DIR,
            "FUS_luc_condensate",
            "analyzed morphology",
            "nowatershed",
            "combined_area.tsv",
        ),
        "title": "FUS / luciferase condensates",
    },
}

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary. Filenames may use
# ED numbers (ed674) and tables may use short labels (H2); both resolve here.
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


def parse_rna_and_replicate(fname):
    """ed80-01_morphology.csv -> ('ed80', '01'); wt-05_morphology.csv -> ('wt', '05')."""
    m = re.match(r"(.+?)-(\d+)_morphology\.csv$", fname)
    if not m:
        return None, None
    return m.group(1), m.group(2)


def load_morphology_dir(indir):
    """Folder of <rna>-<replicate>_morphology.csv; RNA comes from the filename."""
    indir = Path(indir)
    if not indir.is_dir():
        raise SystemExit(f"Input directory does not exist: {indir}")

    files = sorted(p for p in indir.glob("*_morphology.csv") if not p.name.startswith("._"))
    if not files:
        raise SystemExit(f"No *_morphology.csv files found in: {indir}")

    dfs = []
    for f in files:
        rna_raw, replicate = parse_rna_and_replicate(f.name)
        if rna_raw is None:
            print(f"Skipping unrecognized filename: {f.name}")
            continue
        label = resolve_label(rna_raw)
        if label is None:
            print(f"Skipping {f.name}: '{rna_raw}' is not an RNA in {os.path.basename(ED_FASTA)}")
            continue

        try:
            df = pd.read_csv(f)
        except Exception as e:
            print(f"Skipping {f.name} because it could not be read: {e}")
            continue

        unnamed = [c for c in df.columns if str(c).startswith("Unnamed:")]
        if unnamed:
            df = df.drop(columns=unnamed)

        df["cond_rna"] = label
        df["replicate"] = replicate
        df["source_file"] = f.name
        dfs.append(df)

    if not dfs:
        raise SystemExit("No readable morphology CSV files were found.")
    return pd.concat(dfs, ignore_index=True)


def load_combined_table(path, exclude_day2=False):
    """A combined_area.tsv carrying Area, Circ. and a cond_rna column."""
    if not os.path.isfile(path):
        raise SystemExit(f"Input table does not exist: {path}")

    sep = "," if str(path).lower().endswith(".csv") else "\t"
    df = pd.read_csv(path, sep=sep)

    if "cond_rna" not in df.columns:
        raise SystemExit(f"{os.path.basename(path)} has no 'cond_rna' column")

    if exclude_day2 and "day" in df.columns:
        day = pd.to_numeric(
            df["day"].astype(str).str.strip().str.lower().str.replace(r"^day\s*", "", regex=True),
            errors="coerce",
        )
        before = len(df)
        df = df[day != 2].copy()
        print(f"excluded day 2: {before - len(df)} of {before} rows dropped")

    df["cond_rna"] = df["cond_rna"].map(resolve_label)
    return df


def plot_dataset(df, out_path, title, args):
    xcol, ycol, groupcol = "Area", "Circ.", "cond_rna"

    for c in [xcol, ycol, groupcol]:
        if c not in df.columns:
            raise SystemExit(f"Missing required column: {c}. Columns are: {list(df.columns)}")

    df[xcol] = pd.to_numeric(df[xcol], errors="coerce")
    df[ycol] = pd.to_numeric(df[ycol], errors="coerce")

    df = df.dropna(subset=[xcol, ycol, groupcol]).copy()
    df[groupcol] = df[groupcol].astype(str)

    # keep only RNAs in desired order
    df = df[df[groupcol].isin(RNA_ORDER)].copy()
    if df.empty:
        raise SystemExit("No rows left after filtering to the requested RNA names.")

    if args.shuffle:
        df = df.sample(frac=1.0, random_state=args.seed).reset_index(drop=True)

    point_colors = df[groupcol].map(lambda x: COLOR_MAP.get(x, "#000000")).values

    plt.rcParams["pdf.use14corefonts"] = True
    fig, ax = plt.subplots(figsize=(4, 3))

    ax.scatter(
        df[xcol],
        df[ycol],
        s=args.s,
        marker="o",
        c=point_colors,
        edgecolors="k",
        linewidths=args.lw,
    )

    if args.logx:
        ax.set_xscale("log")

    ax.set_xlabel("Area (um^2)")
    ax.set_ylabel("Circularity")
    ax.set_title(f"Circularity vs Area\n{title}", fontsize=9)

    if args.xmax and args.xmax > 0:
        ax.set_xlim(0, args.xmax)

    def legend_handle(color):
        return plt.Line2D(
            [0], [0],
            marker="o",
            linestyle="",
            markerfacecolor=color,
            markeredgecolor="k",
            markersize=6,
        )

    present = set(df[groupcol].unique())
    handles, labels = [], []
    for rna in RNA_ORDER:
        if rna in present:
            handles.append(legend_handle(COLOR_MAP[rna]))
            labels.append(rna)

    ax.legend(handles, labels, title="RNA", frameon=False,
              bbox_to_anchor=(1.02, 1), loc="upper left")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote: {out_path}")

    print("Counts by RNA:")
    print(df[groupcol].value_counts().reindex(RNA_ORDER).fillna(0).astype(int).to_string())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", choices=sorted(DATASETS) + ["both"], default="both",
                    help="Which dataset to plot (default: both)")
    ap.add_argument("--indir", default=None,
                    help="Folder of *_morphology.csv files; overrides --dataset")
    ap.add_argument("--combined", default=None,
                    help="A combined_area.tsv with a cond_rna column; overrides --dataset")
    ap.add_argument("--out", default=None, help="Output path when a single input is given")
    ap.add_argument("--out_dir", default=SCRIPT_DIR,
                    help="Folder for output PDFs; default is next to this script")
    ap.add_argument("--exclude_day2", action=argparse.BooleanOptionalAction, default=False,
                    help="For combined tables with a 'day' column, drop day 2 (default: off)")
    ap.add_argument("--s", type=float, default=25, help="Marker size (points^2)")
    ap.add_argument("--lw", type=float, default=0.5, help="Outline linewidth")
    ap.add_argument("--logx", action="store_true", help="Log10 x-axis for Area")
    ap.add_argument("--xmax", type=float, default=40.0, help="x-axis max (set <=0 to disable)")
    ap.add_argument(
        "--shuffle",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Interleave the droplets of all RNAs before plotting (default: on). "
             "Without it the points are drawn in whole-RNA blocks, so whichever "
             "RNA is drawn last sits on top of the others. The shuffle uses a "
             "fixed --seed, so the figure is still reproducible. "
             "Pass --no-shuffle to keep the file order.",
    )
    ap.add_argument("--seed", type=int, default=0, help="Random seed for --shuffle")
    args = ap.parse_args()

    # Explicit input overrides the dataset presets
    if args.indir or args.combined:
        if args.indir and args.combined:
            raise SystemExit("Pass either --indir or --combined, not both")
        if args.indir:
            df = load_morphology_dir(args.indir)
            title = str(args.indir)
        else:
            df = load_combined_table(args.combined, args.exclude_day2)
            title = str(args.combined)
        out = args.out or os.path.join(args.out_dir, "circ_vs_area.pdf")
        plot_dataset(df, out, title, args)
        return

    names = sorted(DATASETS) if args.dataset == "both" else [args.dataset]
    for name in names:
        spec = DATASETS[name]
        print(f"\n=== {name} ===")
        print(f"input : {spec['path']}")
        if spec["mode"] == "dir":
            df = load_morphology_dir(spec["path"])
        else:
            df = load_combined_table(spec["path"], args.exclude_day2)
        out = args.out if (args.out and len(names) == 1) else os.path.join(
            args.out_dir, f"{name}_circ_vs_area.pdf"
        )
        plot_dataset(df, out, spec["title"], args)


if __name__ == "__main__":
    main()
