#!/usr/bin/env python3
import os, re, glob, warnings
from math import ceil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ======================
# Settings
# ======================
# Paths are relative to this script: <repo>/script_final/plotting_script/fig2a_4b/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root  = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))
mp_dir     = os.path.join(repo_root, "source_data", "04_mass photometry")

# Datasets to plot: name -> folder of *_events.csv files.
# Output for each goes to <script_dir>/<name>/
datasets = {
    "CLN3":    os.path.join(mp_dir, "CLN3", "CLN3_raw_events"),
    "nanoluc": os.path.join(mp_dir, "nanoluc", "nanoluc_raw_events"),
}

# Label style toggle: "rna-index" (e.g., L1-005) or "rna" (e.g., L1)
oreder_label = "rna"   # use "rna-index" to show replicate id too
# oreder_label = "rna-index"

# >>> Choose which experiment indices (replicates) to include. None = all.
# Accepts strings with leading zeros OR plain ints, e.g. ["006","008"] or [6, 8]
choose_index = None

# ======================
# RNA labels, read from the design FASTA
# ======================
# The RNA name is taken from the filename (001_WT_25nM_events.csv -> "WT") and
# resolved against the design FASTA, whose header lines are the only definition
# of the ED-number <-> short-label relationship (e.g. ">CLN3_ED674_H2").
# Files that name no known RNA (such as the calibration ladder) are skipped.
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
    """Canonical short label for a token, or None if it names no known RNA."""
    if token is None:
        return None
    token = str(token).strip()
    if re.match(r"^(wt|[lh]\d+)$", token, re.IGNORECASE) and token.upper() in known_labels:
        return token.upper()
    match = re.search(r"ed[_-]?(\d+)", token, re.IGNORECASE)
    if match:
        return ed_to_label.get(match.group(1))
    return None


custom_colors = ["#31a355","#a1da9b","#e5f5e0","#999999","#ccc9e2","#756bb2","#55278f"]
base_color_map = {k:v for k,v in zip(rna_order, custom_colors)}
default_color  = "#BBBBBB"

value_col    = "calibrated_values"   # column to plot
robust_range = True                  # use 1–99% for x-limits per concentration
grid_n       = 800                   # x-resolution for smooth curves

# --- Smoothing controls ---
method     = "kde"     # "kde" (scipy) or "hist_smooth" (no-scipy fallback)
bw_mult    = 1.0
bins_hist  = 120
sigma_bins = 1.25

# Ridgeline layout
height_scale  = 2.0
overlap_frac  = 0.8
fill_alpha    = 0.50
edge_lw       = 1.0
edge_aa       = True
mean_line_w   = 0      # keep 0 to hide mean markers (set >0 to show)
mean_line_clr = "k"

# --- Peak-height normalization (equalize max height across ridges) ---
uniform_peak_height = True
target_peak         = 1.0

# Figure sizing (auto-scale height by number of ridges)
fig_w  = 7.0
row_h  = 0.55   # inches per ridge (tweak to taste)
min_h  = 3.0

# ======================
# Global font sizes (adjust once here)
# ======================
SCALE = 1.8  # try 0.9, 1.1, 1.25 to scale all text
BASE  = 9

plt.rcParams.update({
    "font.size": BASE * SCALE,          # base font
    "axes.titlesize": 12 * SCALE,       # axes title
    "axes.labelsize": 11 * SCALE,       # x/y labels
    "xtick.labelsize": BASE * SCALE,    # x tick labels
    "ytick.labelsize": BASE * SCALE,    # y tick labels
})

# If you also want per-axes overrides, set these and they're applied below.
FS_TITLE = 12 * SCALE
FS_LABEL = 11 * SCALE
FS_TICK  = BASE * SCALE

# ======================
# Helpers
# ======================
# Filenames look like 001_WT_25nM_events.csv: index, RNA label, concentration.
fname_re = re.compile(
    r"^(?P<idx>\d+)_(?P<rna>[^_]+)_(?P<conc>\d*\.?\d+)(?P<unit>nM|uM|mM)?_events\.csv$",
    re.IGNORECASE,
)

# concentration in filenames is double the actual; halve it here
def parse_meta(path):
    base = os.path.basename(path)
    m = fname_re.match(base)
    if not m:
        return None
    idx = m.group("idx")        # e.g., "005"
    rna_id = m.group("rna")     # e.g., "L1"
    conc_raw_str = m.group("conc")  # e.g., "25"

    # Not a designed RNA (e.g. the calibration ladder) -> caller skips the file
    rna_label = resolve_label(rna_id)
    if rna_label is None:
        return None

    conc_raw = float(conc_raw_str)
    conc_val = conc_raw / 2.0
    conc_str = f"{conc_val:g}"

    return {
        "index": idx,
        "rna_id": rna_id,
        "rna_label": rna_label,
        "conc": conc_str,     # string for labels/filenames
        "conc_val": conc_val, # numeric if needed
        "conc_raw": conc_raw, # original
    }

def density_kde(vec, x, bw_mult=1.0):
    try:
        from scipy.stats import gaussian_kde
    except Exception:
        return None
    v = vec[np.isfinite(vec)]
    if v.size < 2:
        return np.zeros_like(x)
    def bw_scott(obj): return obj.scotts_factor() * bw_mult
    kde = gaussian_kde(v, bw_method=bw_scott)
    y = kde.evaluate(x)
    area = np.trapz(y, x)
    if area > 0: y /= area
    return y

def density_hist_smooth(vec, x, lo, hi, bins=bins_hist, sigma_bins=sigma_bins):
    v = vec[np.isfinite(vec)]
    if v.size == 0:
        return np.zeros_like(x)
    hist, edges = np.histogram(v[(v >= lo) & (v <= hi)], bins=bins, density=True)
    mids = 0.5 * (edges[:-1] + edges[1:])
    y = np.interp(x, mids, hist, left=0.0, right=0.0)
    sigma_px = sigma_bins * (grid_n / bins)
    L = max(3, int(ceil(6 * sigma_px)) | 1)
    t = np.linspace(-3 * sigma_px, 3 * sigma_px, L)
    g = np.exp(-0.5 * (t / sigma_px) ** 2); g /= g.sum()
    y = np.convolve(y, g, mode="same")
    area = np.trapz(y, x)
    if area > 0: y /= area
    return y

def ridgeline_for_concentration(conc, label_to_vals, ordered_keys, tick_labels, color_lookup, outfile):
    # --- x-limits over all replicates
    all_vals = []
    for key in ordered_keys:
        v = label_to_vals.get(key, None)
        if v is not None:
            all_vals.append(v[np.isfinite(v)])
    if not all_vals:
        warnings.warn(f"[{conc}] No data to plot.")
        return False
    all_vals = np.concatenate(all_vals)
    if all_vals.size == 0:
        warnings.warn(f"[{conc}] All arrays empty after filtering.")
        return False

    if robust_range:
        lo = float(np.percentile(all_vals, 1.0))
        hi = float(np.percentile(all_vals, 99.0))
        if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
            lo, hi = float(all_vals.min()), float(all_vals.max())
    else:
        lo, hi = float(all_vals.min()), float(all_vals.max())

    xgrid = np.linspace(lo, hi, grid_n)

    # --- densities (area=1), then peak-normalize if requested
    densities = {}
    max_peak = 0.0
    for key in ordered_keys:
        v = label_to_vals[key]
        if method == "kde":
            y = density_kde(v, xgrid, bw_mult=bw_mult)
            if y is None:
                y = density_hist_smooth(v, xgrid, lo, hi)
        else:
            y = density_hist_smooth(v, xgrid, lo, hi)

        if y.size:
            if uniform_peak_height:
                m = float(y.max())
                if m > 0:
                    y = y * (target_peak / m)
            densities[key] = y
            max_peak = max(max_peak, float(y.max()))
        else:
            densities[key] = y

    base_peak = (target_peak if uniform_peak_height else max_peak)
    if base_peak <= 0:
        warnings.warn(f"[{conc}] All densities are zero.")
        return False

    n = len(ordered_keys)
    step = base_peak * height_scale * (1.0 - overlap_frac)
    row_pos = np.arange(n) * step  # uniform spacing regardless of individual heights

    # --- figure
    fig_w_local = 5.0
    row_h_local = 0.8  # inches per ridge
    fig_h = max(3.0, row_h_local * n)  # n = number of labels
    fig, ax = plt.subplots(figsize=(fig_w_local, fig_h))

    for j, key in enumerate(ordered_keys):
        y0 = row_pos[j]
        y = densities[key]
        if y.size == 0:
            continue
        c = color_lookup.get(key, default_color)
        ax.fill_between(xgrid, y0, y0 + y, facecolor=c, alpha=fill_alpha, linewidth=0)
        ax.plot(xgrid, y0 + y, color=c, linewidth=edge_lw, antialiased=edge_aa, zorder=3)

        if mean_line_w > 0:
            vv = label_to_vals[key]; vv = vv[np.isfinite(vv)]
            if vv.size:
                mu = float(np.mean(vv))
                ax.vlines(mu, y0, y0 + base_peak * 0.9,
                          colors=mean_line_clr, linewidth=mean_line_w, alpha=0.95)

    # axes/labels (with per-axis font sizes)
    ax.set_xlim(0, hi)
    ax.set_ylim(-0.1 * step, (n - 1) * step + base_peak * 1.1)
    ax.set_xlabel("Calibrated RNA size (nt)", fontsize=FS_LABEL)
    ylabel = "RNA replicate (peak-normalized)" if oreder_label == "rna-index" else "RNA (peak-normalized)"
    ax.set_ylabel(ylabel, fontsize=FS_LABEL)
    ax.set_yticks(row_pos + 0.5 * step)      # even spacing
    ax.set_yticklabels(tick_labels)           # labels per toggle
    ax.set_title(f"Event distributions RNA conc {conc} nM",
                 fontsize=FS_TITLE)

    # tick label sizes
    ax.tick_params(axis="x", labelsize=FS_TICK)
    ax.tick_params(axis="y", labelsize=FS_TICK)
    for lab in ax.get_yticklabels():
        lab.set_fontsize(FS_TICK)

    os.makedirs(os.path.dirname(outfile), exist_ok=True)
    plt.tight_layout()
    plt.savefig(outfile, bbox_inches="tight")
    plt.close(fig)
    print(f"- saved: {outfile}")
    return True

# ======================
# Prepare index filter set
# ======================
choose_index_set = None
if choose_index is not None:
    choose_index_set = set()
    for item in choose_index:
        try:
            choose_index_set.add(int(str(item)))
        except Exception:
            warnings.warn(f"Bad choose_index entry: {item!r}; skipping.")

# ======================
# Load all *_events.csv and organize by concentration (KEEP REPLICATES SEPARATE)
# ======================
def process_dataset(dataset_name, folder, out_dir):
    """Load one folder of *_events.csv and draw a ridgeline per concentration."""
    print(f"\n=== {dataset_name} ===")
    print(f"input : {folder}")

    paths = sorted(glob.glob(os.path.join(folder, "*_events.csv")))
    if not paths:
        warnings.warn(f"No *_events.csv files in {folder}; skipping {dataset_name}.")
        return

    # conc -> list of entries {rna_label, rep_id, vals}
    entries_by_conc = {}
    skipped = []
    for fp in paths:
        meta = parse_meta(fp)
        if meta is None:
            skipped.append(os.path.basename(fp))
            continue

        # ---- Filter by chosen indices (if provided)
        if choose_index_set is not None:
            try:
                idx_int = int(meta["index"])
            except Exception:
                warnings.warn(f"Non-numeric index {meta['index']!r} in {os.path.basename(fp)}; skipping.")
                continue
            if idx_int not in choose_index_set:
                continue

        try:
            df = pd.read_csv(fp)
        except Exception as e:
            warnings.warn(f"Failed to read {os.path.basename(fp)}: {e}")
            continue
        if value_col not in df.columns:
            warnings.warn(f"{os.path.basename(fp)} missing '{value_col}'; skipping.")
            continue

        vals = df[value_col].to_numpy(float)
        vals = vals[np.isfinite(vals)]
        if vals.size == 0:
            continue

        conc = meta["conc"]                   # as string, e.g., "12.5"
        rna  = meta["rna_label"]              # e.g., "L1"
        rep  = meta["index"]                  # e.g., "005"
        entries_by_conc.setdefault(conc, []).append(
            {"rna_label": rna, "rep_id": rep, "vals": vals}
        )

    if skipped:
        print(f"skipped {len(skipped)} non-sample file(s): {', '.join(skipped)}")

    # ======================
    # Plot ridgeline per concentration (each replicate = its own ridge)
    # ======================
    if not entries_by_conc:
        warnings.warn(f"No valid calibrated values to plot for {dataset_name}.")
        return

    os.makedirs(out_dir, exist_ok=True)

    for conc, entries in sorted(entries_by_conc.items(), key=lambda kv: (float(kv[0]), kv[0])):
        # group by RNA for ordering, sort replicates within RNA by rep_id (numeric if possible)
        groups = {}
        for e in entries:
            groups.setdefault(e["rna_label"], []).append(e)

        ordered_keys = []   # internal unique keys per ridge (always include index to avoid collisions)
        tick_labels  = []   # what appears on the y-axis (depends on oreder_label)
        label_to_vals  = {}
        color_lookup   = {}

        # preferred RNA order, then any unexpected labels
        ordered_rnas = [s for s in rna_order if s in groups] + sorted(set(groups.keys()) - set(rna_order))

        for rna in ordered_rnas:
            reps = groups[rna]
            # sort by numeric rep_id if possible
            def rep_key(x):
                try:
                    return int(x["rep_id"])
                except Exception:
                    return x["rep_id"]
            reps_sorted = sorted(reps, key=rep_key)
            for e in reps_sorted:
                lab_key = f"{rna}-{e['rep_id']}"         # unique key
                disp    = (lab_key if oreder_label == "rna-index" else rna)  # y-axis text

                ordered_keys.append(lab_key)
                tick_labels.append(disp)
                label_to_vals[lab_key] = e["vals"]
                color_lookup[lab_key]  = base_color_map.get(rna, default_color)

        outfile = os.path.join(
            out_dir, f"{dataset_name}_events_ridgeline_conc_{conc}nM.pdf"
        )
        ridgeline_for_concentration(
            conc, label_to_vals, ordered_keys, tick_labels, color_lookup, outfile
        )


for dataset_name, dataset_folder in datasets.items():
    process_dataset(
        dataset_name, dataset_folder, os.path.join(script_dir, dataset_name)
    )
