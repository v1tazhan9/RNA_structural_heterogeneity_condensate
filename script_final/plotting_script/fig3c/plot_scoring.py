#!/usr/bin/env python3
"""Stacked bars of live-cell condensate scoring, parsed from the source counts.

Reads source_data/08_live cell condensate scoring/scoring counts.txt, which
records, per RNA and per category, the scored images and how many hyphae each
contributed, ending in a "TOTAL=" for the category:

    ed80 - big blobs: ed80-01-1 (2 hyphae), ... TOTAL=57
         - intermediate: ... TOTAL=18
         - networks: TOTAL=0

Each bar is one RNA; the three segments are the fraction of that RNA's scored
hyphae falling in each category. The script checks every TOTAL= against the
sum of the per-image counts on the same line and warns on any disagreement.
"""

import os
import re

import numpy as np
import matplotlib.pyplot as plt

# Paths are relative to this script: <repo>/script_final/plotting_script/fig3c/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
counts_file = os.path.join(
    repo_root, "source_data", "08_live cell condensate scoring", "scoring counts.txt"
)
out_pdf = os.path.join(script_dir, "live cells scored.pdf")

# Categories in stacking order (bottom to top), with their display names
CATEGORIES = [
    ("big blobs", "big condensates"),
    ("intermediate", "intermediate"),
    ("networks", "network"),
]
COLORS = ["#2ca25f", "#99d8c9", "#e5f5f9"]

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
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
    """Canonical short label for a token ('wt', 'ed674', '674'), else None."""
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in known_labels:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    if token.isdigit():
        return ed_to_label.get(token)
    return None


def parse_counts(path):
    """Return {label: {category: n_hyphae}} from the scoring notes."""
    text = open(path).read()
    # Each RNA block starts at the left margin as "<name> - "
    blocks = re.split(r"\n(?=\S+ +- )", text)

    scores = {}
    for block in blocks:
        head = re.match(r"(\S+) +- ", block)
        if not head:
            continue
        label = resolve_label(head.group(1))
        if label is None:
            continue

        per_category = {}
        for key, _ in CATEGORIES:
            found = re.search(rf"{re.escape(key)}:(.*?)TOTAL=(\d+)", block, re.S)
            if not found:
                print(f"[warn] {label}: no '{key}' entry")
                continue
            total = int(found.group(2))
            # cross-check against the per-image counts on the same line
            listed = sum(
                int(n) for n in re.findall(r"\((\d+) hyphae?\)", found.group(1))
            )
            if listed != total:
                print(
                    f"[warn] {label} {key}: TOTAL={total} but the listed images "
                    f"sum to {listed}"
                )
            per_category[key] = total

        if per_category:
            scores[label] = per_category
    return scores


scores = parse_counts(counts_file)
if not scores:
    raise SystemExit(f"No RNA blocks parsed from {counts_file}")

names = [lab for lab in rna_order if lab in scores]
missing = [lab for lab in rna_order if lab not in scores]
if missing:
    print(f"[note] not scored, so absent from the figure: {', '.join(missing)}")

# ======================
# Proportions
# ======================
totals = {lab: sum(scores[lab].values()) for lab in names}
print("\nhyphae scored per RNA:")
for lab in names:
    parts = "  ".join(f"{key}={scores[lab].get(key, 0)}" for key, _ in CATEGORIES)
    print(f"  {lab:3s} n={totals[lab]:3d}   {parts}")

counts = {}
for key, display in CATEGORIES:
    counts[display] = np.array(
        [scores[lab].get(key, 0) / totals[lab] if totals[lab] else 0.0 for lab in names]
    )

# ======================
# Stacked bars
# ======================
width = 0.5
fig, ax = plt.subplots()
bottom = np.zeros(len(names))

for (display, values), color in zip(counts.items(), COLORS):
    ax.bar(names, values, width, label=display, bottom=bottom, color=color, edgecolor="k")
    bottom += values

plt.ylabel("proportion of hyphae", fontsize=20)
plt.ylim([0, 1])
ax.legend(loc="upper right")
ax.set_box_aspect(1)
plt.tight_layout()
plt.savefig(out_pdf, bbox_inches="tight")
plt.close(fig)
print(f"\nSaved: {out_pdf}")
