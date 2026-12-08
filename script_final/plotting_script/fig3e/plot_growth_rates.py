#!/usr/bin/env python3
"""Violin plots of Ashbya hyphal growth rates by CLN3 allele.

Reads source_data/05_ashbya growth rate/compiledAllGrowthRateData.csv, whose
Strain column holds the ED number (80, 82, 644, 674) or "WT". Those are
resolved to the short labels through CLN3_ED.fasta, so the figure and every
other figure in the paper name the RNAs the same way.
"""

import csv
import os
import re

import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

# Paths are relative to this script: <repo>/script_final/plotting_script/fig3e/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
filename = os.path.join(
    repo_root, "source_data", "05_ashbya growth rate", "compiledAllGrowthRateData.csv"
)
out_pdf = os.path.join(script_dir, "Figure_growth_rate.pdf")

STRAIN_COL = 1      # Strain
RATE_COL = 2        # GrowthRate

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ed_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

preferred_order = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]

# Colours keyed by label, matching the rest of the figures
color_map = {
    "L1": "#31a355",
    "L2": "#a1da9b",
    "L3": "#e5f5e0",
    "WT": "#999999",
    "H1": "#ccc9e2",
    "H2": "#756bb2",
    "H3": "#55278f",
}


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


ed_to_label, known_labels = load_ed_labels(ed_fasta)

rna_order = [lab for lab in preferred_order if lab in known_labels]
rna_order += [lab for lab in known_labels if lab not in rna_order]


def resolve_label(token):
    """Canonical short label for a token ('WT', '674', 'ed674'), else None."""
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in known_labels:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    if token.isdigit():  # the Strain column holds a bare ED number
        return ed_to_label.get(token)
    return None


# ======================
# Load
# ======================
rates = {}
skipped = {}
with open(filename) as handle:
    reader = csv.reader(handle)
    next(reader, None)  # header
    for row in reader:
        if len(row) <= RATE_COL or not row[STRAIN_COL].strip():
            continue
        label = resolve_label(row[STRAIN_COL])
        if label is None:
            skipped[row[STRAIN_COL]] = skipped.get(row[STRAIN_COL], 0) + 1
            continue
        try:
            rates.setdefault(label, []).append(float(row[RATE_COL]))
        except ValueError:
            continue

if skipped:
    print(f"[warn] unrecognised Strain values skipped: {skipped}")

names = [lab for lab in rna_order if lab in rates]
missing = [lab for lab in rna_order if lab not in rates]
if missing:
    print(f"[note] no growth-rate data, so absent from the figure: {', '.join(missing)}")

for label in names:
    print(f"{label}: n={len(rates[label])}")

# ======================
# Plot
# ======================
fig, ax = plt.subplots(figsize=(8, 6))
myplot = ax.violinplot(
    [rates[label] for label in names],
    points=5000, showmedians=True, showextrema=False,
)

vp = myplot["cmedians"]
vp.set_edgecolor("w")
vp.set_linewidth(2)
for label, body in zip(names, myplot["bodies"]):
    body.set_facecolor(color_map.get(label, "#bbbbbb"))
    body.set_edgecolor("k")
    body.set_linewidth(2)
    body.set_alpha(1)

ax.set_ylim([0, 120])
ax.set_ylabel("growth rates", fontsize=20)
ax.set_xticks(range(1, len(names) + 1))
ax.set_xticklabels(names)
ax.tick_params(axis="both", which="major", labelsize=15)

fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight")
plt.close(fig)
print(f"Saved: {out_pdf}")

# ======================
# Pairwise comparison (Mann-Whitney U, two-sided)
# ======================
if "H1" in rates and "H2" in rates:
    _, p = mannwhitneyu(rates["H1"], rates["H2"])
    print(f"Mann-Whitney U, H1 vs H2: p = {p:.3g}")
