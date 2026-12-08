#!/usr/bin/env python3
"""Stacked bars of mass-photometry species fractions per RNA and concentration.

Reads the per-replicate fraction tables in source_data/04_mass photometry/ and
draws, for each dataset, one grouped-and-stacked bar chart: monomer / dimer /
trimer fraction, mean +/- SD over replicates.
"""

import os
import re
import warnings

import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ======================
# Paths
# ======================
# Paths are relative to this script: <repo>/script_final/plotting_script/fig2b_4c/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
mp_dir = os.path.join(repo_root, "source_data", "04_mass photometry")

# Datasets to plot: name -> fraction CSV. Output goes to <script_dir>/<name>_mp_stacked_bar.pdf
datasets = {
    "CLN3": os.path.join(mp_dir, "CLN3", "CLN3_mp_fraction.csv"),
    "nanoluc": os.path.join(mp_dir, "nanoluc", "nanoluc_mp_fraction.csv"),
}

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary. The RNA column may
# hold either a short label ("H2") or an ED number ("674").
ed_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

preferred_order = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]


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
            if ed_to_label.get(number, label) != label:
                warnings.warn(
                    f"ED{number} names both {ed_to_label[number]} and {label} in "
                    f"{os.path.basename(fasta_path)}; the ED number alone is ambiguous."
                )
            ed_to_label[number] = label
            if label not in labels:
                labels.append(label)

    if not ed_to_label:
        raise ValueError(f"No '<construct>_ED<number>_<label>' headers in {fasta_path}")
    return ed_to_label, labels


ed_to_label, known_labels = load_ed_labels(ed_fasta)

rna_order = [lab for lab in preferred_order if lab in known_labels]
rna_order += [lab for lab in known_labels if lab not in rna_order]


def resolve_label(token):
    """Canonical short label for a token, or None if it names no known RNA.

    Accepts a short label ("H2", "wt"), a bare ED number ("674") or an ED
    token ("ed674").
    """
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in known_labels:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    if token.isdigit():  # bare ED number, e.g. "674"
        return ed_to_label.get(token)
    return None


# ======================
# Style
# ======================
custom_colors = [
    "#31a355", "#a1da9b", "#e5f5e0", "#999999", "#ccc9e2", "#756bb2", "#55278f",
]
rna_colors = dict(zip(rna_order, custom_colors))
default_color = "#BBBBBB"

species_cols = ["frac_monomer", "frac_dimer", "frac_trimer"]
species_hatch = {
    "frac_monomer": "",
    "frac_dimer": "..",
    "frac_trimer": "\\\\",
}
species_names = ["Monomer", "Dimer", "Trimer"]

conc_col = "conc (nM)"


def plot_dataset(dataset_name, csv_path, out_pdf):
    """Draw the grouped stacked-bar chart for one fraction table."""
    print(f"\n=== {dataset_name} ===")
    print(f"input : {csv_path}")

    if not os.path.isfile(csv_path):
        warnings.warn(f"Missing {csv_path}; skipping {dataset_name}.")
        return

    data = pd.read_csv(csv_path)

    missing = {conc_col, "RNA", *species_cols} - set(data.columns)
    if missing:
        warnings.warn(f"{os.path.basename(csv_path)} missing columns {sorted(missing)}; skipping.")
        return

    # Resolve RNA names to canonical labels
    data["RNA"] = data["RNA"].map(resolve_label)
    unknown = int(data["RNA"].isna().sum())
    if unknown:
        warnings.warn(f"{unknown} row(s) name no known RNA; dropping them.")
        data = data.dropna(subset=["RNA"])

    if data.empty:
        warnings.warn(f"No usable rows in {os.path.basename(csv_path)}; skipping.")
        return

    # === Mean and SD for each (RNA, concentration) pair ===
    grouped = data.groupby(["RNA", conc_col])[species_cols]
    mean_df = grouped.mean().reset_index()
    std_df = grouped.std().reset_index()
    n_df = grouped.size().reset_index(name="n")

    concs = sorted(mean_df[conc_col].unique())
    rnas = [r for r in rna_order if r in set(mean_df["RNA"])]

    print(f"concentrations: {concs}")
    print(f"RNAs (plot order): {', '.join(rnas)}")
    print("replicates per (RNA, conc):")
    for conc in concs:
        counts = [
            f"{r}={int(n_df[(n_df['RNA'] == r) & (n_df[conc_col] == conc)]['n'].iloc[0])}"
            if not n_df[(n_df["RNA"] == r) & (n_df[conc_col] == conc)].empty else f"{r}=0"
            for r in rnas
        ]
        print(f"   {conc} nM: {' '.join(counts)}")

    # === Plotting ===
    bar_width = 0.8 / len(rnas)
    fig, ax = plt.subplots(figsize=(14, 6))

    x_ticks = []
    x_tick_labels = []

    for ci, conc in enumerate(concs):
        for ri, rna in enumerate(rnas):
            x = ci + (ri - len(rnas) / 2) * bar_width
            row_mean = mean_df[(mean_df["RNA"] == rna) & (mean_df[conc_col] == conc)]
            row_std = std_df[(std_df["RNA"] == rna) & (std_df[conc_col] == conc)]
            if row_mean.empty:
                continue

            color = rna_colors.get(rna, default_color)
            bottom = 0.0
            for col in species_cols:
                y = float(row_mean[col].values[0])
                # SD is NaN when a group has a single replicate
                err = 0.0 if row_std.empty else float(row_std[col].values[0])
                if pd.isna(err):
                    err = 0.0
                ax.bar(
                    x, y, bar_width, bottom=bottom,
                    color=color, hatch=species_hatch[col], edgecolor="black",
                    yerr=err, capsize=2 if err > 0 else 0,
                )
                bottom += y

        x_ticks.append(ci)
        x_tick_labels.append(f"{conc:g} nM")

    # === Final formatting ===
    ax.set_xticks(x_ticks)
    ax.set_xticklabels(x_tick_labels)
    ax.set_ylabel("Fraction molecule")
    ax.set_title(f"{dataset_name}: mass photometry species by RNA and concentration")

    # === Legends ===
    rna_legend = [
        mpatches.Patch(color=rna_colors.get(r, default_color), label=r) for r in rnas
    ]
    species_legend = [
        mpatches.Patch(facecolor="white", edgecolor="black", hatch=species_hatch[col], label=name)
        for name, col in zip(species_names, species_cols)
    ]

    legend1 = ax.legend(handles=rna_legend, title="RNA", loc="upper left", bbox_to_anchor=(1.02, 1))
    ax.legend(handles=species_legend, title="Species", loc="lower left", bbox_to_anchor=(1.02, 0))
    ax.add_artist(legend1)

    fig.tight_layout()
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"- saved: {out_pdf}")


for name, csv in datasets.items():
    plot_dataset(name, csv, os.path.join(script_dir, f"{name}_mp_stacked_bar.pdf"))
