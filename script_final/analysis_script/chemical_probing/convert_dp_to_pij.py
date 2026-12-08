#!/usr/bin/env python3
import numpy as np
import pandas as pd
import os
import re
import glob
import warnings

# ======================
# User settings
# ======================
# Paths are relative to this script: <repo>/script_final/analysis_script/chemical_probing/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))

# Input: RNAstructure base-pair probability files from the source data
folder = os.path.join(
    repo_root, "source_data", "02_chemical probing", "RNAstructure model prediction"
)
pattern = "*.dp"  # both *_nodata.dp and *_popavg.dp

# Output: written back into the source-data folder for this experiment, split by
# the tail of the input filename (pij_exports_nodata/ and pij_exports_popavg/)
# so that downstream scripts globbing *_dense.csv see only one variant per folder.
out_base = os.path.join(repo_root, "source_data", "02_chemical probing")

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ed_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "CLN3_ED.fasta")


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


def resolve_label(token):
    """Canonical short label for a token, or None if it names no known RNA.

    Accepts a short label ('H2', 'wt') or an ED number ('ed674', 'ED674').
    """
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in known_labels:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    return None

# Output switches
# Only *_dense.csv is consumed downstream (fig1g arc plot and
# compute_shannon_entropy.py); triples and npz duplicate it, so they are off.
SAVE_TRIPLES_CSV = False
SAVE_DENSE_CSV = True
SAVE_PERNT_CSV = True
SAVE_NPZ = False

# Keep only pairs with pij >= threshold in the sparse triples CSV
P_THRESHOLD = 0.0


# ======================
# Parser
# ======================
def load_rnastructure_dp(path):
    """
    Read RNAstructure text .dp file and return (P, triples_1based)
      - File lines are: i  j  -log10(pij)
      - pij = 10 ** (-value)
      - Indices in file are 1-based; matrix uses 0-based internally.
    """
    triples_0 = []
    max_idx = -1
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) != 3:
                # skip non-data lines (e.g., if a wrong file type is passed)
                continue
            try:
                i = int(parts[0])
                j = int(parts[1])
                neglogp = float(parts[2])
            except ValueError:
                # not numeric; probably not a text .dp line
                continue
            pij = 10.0 ** (-neglogp)
            pij = float(min(max(pij, 0.0), 1.0))  # clamp to [0,1]
            ii, jj = i - 1, j - 1
            triples_0.append((ii, jj, pij))
            if ii > max_idx:
                max_idx = ii
            if jj > max_idx:
                max_idx = jj

    if not triples_0:
        raise ValueError(
            f"No valid triples parsed from {os.path.basename(path)}. Is this RNAstructure text .dp?"
        )

    N = max_idx + 1
    P = np.zeros((N, N), dtype=float)
    # fill symmetric matrix; keep the largest pij if duplicates
    for ii, jj, pij in triples_0:
        if pij > P[ii, jj]:
            P[ii, jj] = pij
            P[jj, ii] = pij

    triples_1 = [(ii + 1, jj + 1, pij) for (ii, jj, pij) in triples_0]
    return P, triples_1


# ======================
# Batch parse & save
# ======================
dp_files = glob.glob(os.path.join(folder, pattern))
if not dp_files:
    warnings.warn(f"No files matched {pattern} in {folder}")

manifest_rows = []

for fp in sorted(dp_files):
    base = os.path.basename(fp)  # e.g., "H1_popavg.dp"
    stem = os.path.splitext(base)[0]  # e.g., "H1_popavg"
    parts = stem.split("_", 1)
    sample_raw = parts[0]  # token before first underscore: "H1"
    tail = parts[1] if len(parts) > 1 else ""  # e.g., "popavg"

    # Resolve to the canonical label from CLN3_ED.fasta (accepts "H2" or "ed674")
    sample = resolve_label(sample_raw)
    if sample is None:
        warnings.warn(
            f"Skipping {base}: '{sample_raw}' is not an RNA in {os.path.basename(ed_fasta)}"
        )
        continue

    # One output folder per variant (nodata / popavg); keep the tail in the
    # filename as well, so downstream label parsing still works.
    out_dir = os.path.join(out_base, f"pij_exports_{tail}" if tail else "pij_exports")
    os.makedirs(out_dir, exist_ok=True)
    out_prefix = os.path.join(out_dir, f"{sample}_{tail}" if tail else sample)

    try:
        P, triples = load_rnastructure_dp(fp)
    except Exception as e:
        warnings.warn(f"Skipping {base}: {e}")
        continue

    # Per-nt pairing / unpaired probabilities
    pairing_prob = P.sum(axis=1)  # sum_j pij
    unpaired_prob = 1.0 - pairing_prob
    pairing_prob = np.clip(pairing_prob, 0.0, 1.0)
    unpaired_prob = np.clip(unpaired_prob, 0.0, 1.0)

    # Save sparse triples
    if SAVE_TRIPLES_CSV:
        df_tr = pd.DataFrame(triples, columns=["i", "j", "pij"])
        if P_THRESHOLD > 0.0:
            df_tr = df_tr[df_tr["pij"] >= P_THRESHOLD]
        df_tr.sort_values(["i", "j"], inplace=True)
        df_tr.to_csv(f"{out_prefix}_triples.csv", index=False)

    # Save dense matrix
    if SAVE_DENSE_CSV:
        df_dense = pd.DataFrame(
            P, index=np.arange(1, P.shape[0] + 1), columns=np.arange(1, P.shape[1] + 1)
        )
        df_dense.to_csv(f"{out_prefix}_dense.csv")

    # Save per-nt probabilities
    if SAVE_PERNT_CSV:
        df_nt = pd.DataFrame(
            {
                "nt_index_1based": np.arange(1, P.shape[0] + 1, dtype=int),
                "pairing_prob": pairing_prob,
                "unpaired_prob": unpaired_prob,
            }
        )
        df_nt.to_csv(f"{out_prefix}_per_nt_probs.csv", index=False)

    # Save NPZ
    if SAVE_NPZ:
        np.savez_compressed(
            f"{out_prefix}.npz",
            P=P,
            pairing_prob=pairing_prob,
            unpaired_prob=unpaired_prob,
        )

    # Add to manifest
    manifest_rows.append(
        {
            "out_dir": out_dir,
            "file": base,
            "sample_raw": sample_raw,
            "sample_mapped": sample,
            "tail": tail,
            "N": int(P.shape[0]),
            "sum_pij": float(
                P.sum() / 2.0
            ),  # each pair counted twice in symmetric matrix
            "mean_pairing_prob": float(pairing_prob.mean()),
        }
    )

# Write a manifest for quick overview (one per output folder)
if manifest_rows:
    df_manifest = pd.DataFrame(manifest_rows)
    for d, grp in df_manifest.groupby("out_dir"):
        grp.drop(columns=["out_dir"]).to_csv(
            os.path.join(d, "manifest.csv"), index=False
        )
    print(
        f"Processed {len(manifest_rows)} file(s). Outputs in: "
        + ", ".join(sorted(df_manifest['out_dir'].unique()))
    )
else:
    print("Processed 0 file(s).")
