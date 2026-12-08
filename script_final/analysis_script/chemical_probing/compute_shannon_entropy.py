#!/usr/bin/env python3
import os
import re
import glob
import numpy as np
import pandas as pd
import warnings

# ======================
# User settings
# ======================
# Paths are relative to this script: <repo>/script_final/analysis_script/chemical_probing/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
data_dir = os.path.join(repo_root, "source_data", "02_chemical probing")

# Input: the pij matrices written by convert_dp_to_pij.py, one run per variant.
# "popavg" (DMS-constrained) is what fig1h plots; "nodata" is the sequence-only
# control folded without reactivity data.
variants = ["popavg", "nodata"]
pattern = "*_dense.csv"
log_base = "2"       # "e" for nats, "2" for bits
save_per_nt = True   # write per-nucleotide CSVs

# ======================
# RNA labels, read from the design FASTA
# ======================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ed_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

# Display order: low ensemble diversity, wild type, high ensemble diversity.
preferred_order = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]


def load_ed_labels(fasta_path):
    """Parse '<construct>_ED<number>_<label>' headers.

    Returns (ed_to_label, order) where ed_to_label maps an ED number such as
    '674' to its short label 'H2'.
    """
    ed_to_label = {}
    found_labels = []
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
            if label not in found_labels:
                found_labels.append(label)

    if not ed_to_label:
        raise ValueError(f"No '<construct>_ED<number>_<label>' headers in {fasta_path}")

    order = [lab for lab in preferred_order if lab in found_labels]
    order += [lab for lab in found_labels if lab not in order]
    return ed_to_label, order


ed_to_label, rna_order = load_ed_labels(ed_fasta)


def resolve_label(token):
    """Canonical short label for a token, or None if it names no known RNA.

    Accepts a short label ('H2', 'wt') or an ED number in any form
    ('ed674', 'ED674', 'ed82A-01').
    """
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in rna_order:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    return None


def label_sort_key(label):
    """Sort key placing labels in rna_order; unknown labels sort last."""
    return (rna_order.index(label), "") if label in rna_order else (len(rna_order), str(label))

# ======================
# Math utils
# ======================
LN2 = np.log(2.0)
EPS = 1e-300      # for safe log(0)
TOL = 1e-6        # warn if sum_j p_ij > 1 by more than this

def _log(x, base="e"):
    if base == "e":
        return np.log(x)
    elif base == "2":
        return np.log(x) / LN2
    else:
        raise ValueError("log_base must be 'e' or '2'")

def _symmetrize_clip_zero_diag(P):
    """Numerical hygiene: finite, [0,1], symmetric, diag=0."""
    P = np.asarray(P, dtype=float)
    P[~np.isfinite(P)] = 0.0
    P = np.clip(P, 0.0, 1.0)
    P = 0.5 * (P + P.T)
    np.fill_diagonal(P, 0.0)
    return P

def pairwise_term_matrix(P, base="e"):
    """
    T_ij = p_ij log_b p_ij + (1 - p_ij) log_b (1 - p_ij)
    (negative of Bernoulli entropy; we'll negate later for 'entropy_*')
    """
    P = np.asarray(P, dtype=float)
    P = np.clip(P, 0.0, 1.0)
    one_minus = 1.0 - P
    term1 = np.where(P > 0.0, P * _log(P + EPS, base), 0.0)
    term2 = np.where(one_minus > 0.0, one_minus * _log(one_minus + EPS, base), 0.0)
    return term1 + term2

def per_nt_entropy_with_unpaired(P, base="e"):
    """
    True per-nt entropy including unpaired:
      H_i = - ( sum_j p_ij log_b p_ij + q_i log_b q_i ), with q_i = 1 - sum_j p_ij
    Returns:
      H_i_base      : (N,) per-nt entropy in chosen base (nats if base='e', bits if base='2')
      q_i           : (N,) unpaired probability
      pair_term_row : (N,) sum_j p_ij log_b p_ij
      q_term_row    : (N,) q_i log_b q_i
    """
    P = _symmetrize_clip_zero_diag(P)
    row_sum = P.sum(axis=1)

    if np.any(row_sum > 1.0 + TOL):
        n_bad = int((row_sum > 1.0 + TOL).sum())
        warnings.warn(f"{n_bad} nt(s) have sum_j p_ij > 1 by > {TOL:.1e}. Clamping q_i to 0.")
    q = np.clip(1.0 - row_sum, 0.0, 1.0)

    pair_term_row = (P * np.where(P > 0.0, _log(P + EPS, base), 0.0)).sum(axis=1)
    q_term_row    = np.where(q > 0.0, q * _log(q + EPS, base), 0.0)

    H_i = -(pair_term_row + q_term_row)
    return H_i, q, pair_term_row, q_term_row

# ======================
# File helpers
# ======================
def label_from_filename(fp):
    """
    Return (canonical_label, tail) for a *_dense.csv written by convert_dp_to_pij.py.
    Example: H1_popavg_dense.csv -> ('H1', 'popavg')

    Only the trailing '_dense' is stripped: the variant tail must survive so that
    popavg and nodata results never overwrite one another.
    """
    stem = os.path.splitext(os.path.basename(fp))[0]
    if stem.endswith("_dense"):
        stem = stem[: -len("_dense")]
    if "_" in stem:
        head, tail = stem.split("_", 1)
    else:
        head, tail = stem, ""
    return resolve_label(head), tail

# ======================
# Main
# ======================
def process_variant(variant):
    """Compute entropies for one pij export folder; returns the summary rows."""
    pij_dir = os.path.join(data_dir, f"pij_exports_{variant}")
    out_dir = os.path.join(data_dir, f"entropy_exports_{variant}")
    os.makedirs(out_dir, exist_ok=True)

    dense_files = sorted(glob.glob(os.path.join(pij_dir, pattern)))
    if not dense_files:
        warnings.warn(
            f"No files matched {pattern} in {pij_dir}. "
            "Run convert_dp_to_pij.py first."
        )

    summary_rows = []

    for fp in dense_files:
        base = os.path.basename(fp)
        sample_mapped, tail = label_from_filename(fp)
        if sample_mapped is None:
            warnings.warn(f"Skipping {base}: not a known RNA in {os.path.basename(ed_fasta)}")
            continue

        # Load and sanitize P
        dfP = pd.read_csv(fp, index_col=0)
        P = _symmetrize_clip_zero_diag(dfP.values.astype(float))
        N = P.shape[0]

        # ---- Pairwise “as written” matrix T ----
        T = pairwise_term_matrix(P, base=log_base)

        iu = np.triu_indices(N, k=1)     # unique pairs (avoid double-count)
        T_pairs = T[iu]
        sum_i_lt_j  = float(np.sum(T_pairs))
        mean_i_lt_j = float(np.mean(T_pairs)) if T_pairs.size else np.nan
        sum_all_ij  = float(np.sum(T))   # double counts (i,j) and (j,i)

        # conventional (negated) entropy-style metrics
        entropy_sum_pairs  = -sum_i_lt_j
        entropy_mean_pairs = -mean_i_lt_j
        entropy_sum_allij  = -sum_all_ij

        # ---- Per-nt entropy including unpaired ----
        H_i_base, q_i, pair_term_row_base, q_term_row_base = per_nt_entropy_with_unpaired(P, base=log_base)

        # Report both units
        if log_base == "e":
            H_i_nats = H_i_base
            H_i_bits = H_i_base / LN2
            pair_term_row_nats = pair_term_row_base
            pair_term_row_bits = pair_term_row_base / LN2
            q_term_row_nats    = q_term_row_base
            q_term_row_bits    = q_term_row_base / LN2
        else:  # base "2"
            H_i_bits = H_i_base
            H_i_nats = H_i_base * LN2
            pair_term_row_bits = pair_term_row_base
            pair_term_row_nats = pair_term_row_base * LN2
            q_term_row_bits    = q_term_row_base
            q_term_row_nats    = q_term_row_base * LN2

        H_avg_nats = float(np.mean(H_i_nats))
        H_avg_bits = float(np.mean(H_i_bits))
        H_sum_nats = float(np.sum(H_i_nats))
        H_sum_bits = float(np.sum(H_i_bits))
        H_min_nats = float(np.min(H_i_nats))
        H_max_nats = float(np.max(H_i_nats))
        H_std_nats = float(np.std(H_i_nats, ddof=1)) if N > 1 else np.nan

        # ---- Per-nt CSV export ----
        if save_per_nt:
            out_prefix = os.path.join(out_dir, f"{sample_mapped}_{tail}" if tail else sample_mapped)
            per_nt_df = pd.DataFrame({
                "nt_index_1based": np.arange(1, N+1, dtype=int),
                "sum_pij_over_j": P.sum(axis=1),
                "q_i_unpaired": q_i,
                "H_i_nats": H_i_nats,
                "H_i_bits": H_i_bits,
                "sum_pij_log_pij_nats": pair_term_row_nats,
                "sum_pij_log_pij_bits": pair_term_row_bits,
                "q_i_log_q_i_nats": q_term_row_nats,
                "q_i_log_q_i_bits": q_term_row_bits,
            })
            per_nt_df.to_csv(f"{out_prefix}_per_nt_entropy.csv", index=False)

        # ---- Summary row ----
        summary_rows.append({
            "file": base,
            "sample_mapped": sample_mapped,
            "tail": tail,
            "N": int(N),
            "log_base": log_base,
            # pairwise (as written + conventional sign)
            "sum_all_ij_as_written": sum_all_ij,
            "sum_i_lt_j_as_written": sum_i_lt_j,
            "mean_i_lt_j_as_written": mean_i_lt_j,
            "entropy_sum_all_ij": entropy_sum_allij,
            "entropy_sum_pairs": entropy_sum_pairs,
            "entropy_mean_pairs": entropy_mean_pairs,
            # per-nt including unpaired (both units)
            "mean_entropy_per_nt_nats": H_avg_nats,
            "mean_entropy_per_nt_bits": H_avg_bits,
            "sum_entropy_over_nt_nats": H_sum_nats,
            "sum_entropy_over_nt_bits": H_sum_bits,
            "min_entropy_nt_nats": H_min_nats,
            "max_entropy_nt_nats": H_max_nats,
            "std_entropy_nt_nats": H_std_nats,
        })

    # ---- Write summary ----
    if summary_rows:
        df_sum = pd.DataFrame(summary_rows)
        df_sum = df_sum.sort_values(
            "sample_mapped", key=lambda col: col.map(label_sort_key)
        )
        out_summary = os.path.join(out_dir, "entropy_summary_with_unpaired.csv")
        df_sum.to_csv(out_summary, index=False)
        print(f"[{variant}] {len(summary_rows)} file(s); summary: {out_summary}")
        if save_per_nt:
            print(f"[{variant}] per-nt files in: {out_dir}")
    else:
        print(f"[{variant}] no results written (no files matched or readable).")

    return summary_rows


def main():
    for variant in variants:
        process_variant(variant)


if __name__ == "__main__":
    main()
