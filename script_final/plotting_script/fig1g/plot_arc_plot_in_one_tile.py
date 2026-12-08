#!/usr/bin/env python3
import os, re, glob, warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Patch, Rectangle
from matplotlib.colors import Normalize, LogNorm
import matplotlib.cm as cm
from matplotlib.ticker import MaxNLocator

# ======================
# Settings
# ======================
# Paths are relative to this script: <repo>/script_final/plotting_script/fig1g/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root  = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))

# Input: DMS-constrained (popavg) pairing probability matrices written by
# analysis_script/chemical_probing/convert_dp_to_pij.py
dense_dir = os.path.join(
    repo_root, "source_data", "02_chemical probing", "pij_exports_popavg"
)
pattern   = "*_dense.csv"
# Output: saved next to this script
out_pdf   = os.path.join(script_dir, "arcplots_diff_tiled_0.01.pdf")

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

# For the discrete colorbar-like legend:
discrete_bar_log_scale = True  # if True, segment lengths use log scale between vmin..vmax

# Column groups (left→right)
columns = [
    ["L1", "L2", "L3"],
    ["WT"],
    ["H1", "H2", "H3"],
]

# Arc rendering controls
min_pij    = 1e-2
top_k      = 1500
line_width = 0.8

# ---- Color controls ----
# Choose: "gradient" (continuous colormap) OR "discrete" (blue/green/yellow for high/moderate/low)
color_mode = "discrete"   # "gradient" or "discrete"

# For "gradient"
cmap_name  = "magma_r"
log_colors = True  # LogNorm for gradient; ignored for discrete

# For "discrete": define bin edges and colors
# Edges interpreted as: [vmin..e1) = low, [e1..e2) = moderate, [e2..vmax] = high
discrete_edges  = (0.03, 0.10)  # (low→moderate, moderate→high)
discrete_colors = {
    "low":      "#FFD700",  # yellow
    "moderate": "#2CA02C",  # green
    "high":     "#1F77B4",  # blue
}

# Layout
fig_width_in   = 10.0   # overall figure width (inches)
col_pad_in     = 0.35   # vertical padding per row (inches) inside each column
label_size     = 10
rna_label_size = 11
y_axis_label   = "Base-pair span |j−i| (nt)"  # left-of-figure y-axis label

# ======================
# Helpers
# ======================
def label_from_filename(fp):
    """Canonical RNA label for a *_dense.csv, e.g. H2_popavg_dense.csv -> 'H2'."""
    stem = os.path.splitext(os.path.basename(fp))[0]
    head = stem.split("_", 1)[0]
    label = resolve_label(head)
    if label is None:
        raise ValueError(f"'{head}' is not an RNA in {os.path.basename(ed_fasta)}")
    return label

def load_dense(fp):
    M = pd.read_csv(fp, index_col=0).values.astype(float)
    M[~np.isfinite(M)] = 0.0
    M = np.clip(M, 0.0, 1.0)
    M = 0.5 * (M + M.T)
    np.fill_diagonal(M, 0.0)
    return M

def collect_files(d):
    files = sorted(glob.glob(os.path.join(d, pattern)))
    if not files:
        warnings.warn(f"No files matched {pattern} in {d}")
    return files

def pij_minmax_over_all(mats, min_p):
    vals = []
    for P in mats.values():
        iu = np.triu_indices(P.shape[0], 1)
        v = P[iu]
        v = v[(v >= min_p) & np.isfinite(v)]
        if v.size:
            vals.append(v)
    if not vals:
        return (min_p, 1.0)
    vcat = np.concatenate(vals)
    vmin = float(np.min(vcat[vcat > 0])) if np.any(vcat > 0) else min_p
    return (max(min_p, vmin), float(np.max(vcat)))

def color_for_pij(p, mode, norm=None, cmap=None, edges=None, dcolors=None):
    if mode == "gradient":
        return cmap(norm(p))
    e1, e2 = edges
    if p < e1:
        return dcolors["low"]
    elif p < e2:
        return dcolors["moderate"]
    else:
        return dcolors["high"]

def draw_arcplot(P, ax, mode, norm, cmap, edges, dcolors, min_p=1e-4, top_k=None, lw=0.8):
    """
    Draw arcs as exact semicircles:
      - center = ((i+j)/2 + 1, 0)
      - width = j - i
      - height = j - i
    """
    n = P.shape[0]
    iu = np.triu_indices(n, k=1)
    pij = P[iu]

    valid = (pij >= min_p) & np.isfinite(pij)
    ii = iu[0][valid]
    jj = iu[1][valid]
    vv = pij[valid]

    if vv.size and (top_k is not None) and (vv.size > top_k):
        idx_top = np.argpartition(vv, -top_k)[-top_k:]
        ii, jj, vv = ii[idx_top], jj[idx_top], vv[idx_top]

    # Short spans first (reduce occlusion)
    dist = jj - ii
    order = np.argsort(dist)
    ii, jj, vv = ii[order], jj[order], vv[order]

    for i, j, p in zip(ii, jj, vv):
        diameter = float(j - i)
        if diameter <= 0:
            continue
        cx = ((i + 1) + (j + 1)) / 2.0
        cy = 0.0
        ax.add_patch(
            Arc(
                (cx, cy),
                width=diameter,
                height=diameter,
                angle=0.0,
                theta1=0.0,
                theta2=180.0,
                lw=lw,
                color=color_for_pij(p, mode, norm=norm, cmap=cmap, edges=edges, dcolors=dcolors),
                alpha=1.0,
            )
        )
    ax.axhline(0, color="k", lw=0.6, alpha=0.6)
    ax.grid(True, axis="y", alpha=0.2, linewidth=0.6)

def add_discrete_colorbar_like(
    fig, ref_ax, e1, e2, colors,
    vmin, vmax,
    label=r"Pairing probability $p_{ij}$",
    log_length=True,
    fontsize=10
):
    """
    Horizontal 'colorbar-like' legend with three segments (low/mod/high)
    placed under `ref_ax`. Segment widths are proportional to either linear
    or log10 spacing over [vmin, e1], [e1, e2], [e2, vmax].
    Labels show numeric boundaries vmin, e1, e2, vmax.
    """
    import numpy as np

    # Safety & clamping
    eps = 1e-12
    vmin = max(vmin, eps)
    vmax = max(vmax, vmin * (1 + eps))
    e1 = float(np.clip(e1, vmin, vmax))
    e2 = float(np.clip(e2, vmin, vmax))
    if e2 < e1:
        e1, e2 = e2, e1

    # Map real value -> unit [0,1]
    if log_length:
        denom = (np.log10(vmax) - np.log10(vmin))
        def to_unit(x):
            x = np.clip(x, vmin, vmax)
            return (np.log10(x) - np.log10(vmin)) / denom if denom > 0 else 0.0
    else:
        rng = (vmax - vmin)
        def to_unit(x):
            x = np.clip(x, vmin, vmax)
            return (x - vmin) / rng if rng > 0 else 0.0

    # Unit positions
    x0 = 0.0            # vmin
    x1 = to_unit(e1)
    x2 = to_unit(e2)
    x3 = 1.0            # vmax

    # Place bar under the reference axis
    pos   = ref_ax.get_position(fig)
    bar_h = 0.025
    vgap  = 0.012
    y0 = max(pos.y0 - vgap - bar_h, 0.02)  # clamp inside figure
    x0_fig = pos.x0
    w_fig  = pos.width

    bar_ax = fig.add_axes([x0_fig, y0, w_fig, bar_h])
    bar_ax.set_xlim(0, 1)
    bar_ax.set_ylim(0, 1)
    bar_ax.axis("off")

    # Segments
    bar_ax.add_patch(Rectangle((x0, 0), x1 - x0, 1, facecolor=colors["low"],      edgecolor="none", transform=bar_ax.transAxes))
    bar_ax.add_patch(Rectangle((x1, 0), x2 - x1, 1, facecolor=colors["moderate"], edgecolor="none", transform=bar_ax.transAxes))
    bar_ax.add_patch(Rectangle((x2, 0), x3 - x2, 1, facecolor=colors["high"],     edgecolor="none", transform=bar_ax.transAxes))

    # Boundary ticks & labels
    tick_y = -0.15
    ticks = [(x0, vmin), (x1, e1), (x2, e2), (x3, vmax)]
    for xv, val in ticks:
        bar_ax.plot([xv, xv], [0, 1], lw=0.8, color="white", alpha=0.9, transform=bar_ax.transAxes)
        bar_ax.text(xv, tick_y, f"{val:g}", ha="center", va="top",
                    fontsize=fontsize*0.9, transform=bar_ax.transAxes)

    # Segment labels (optional)
    bar_ax.text((x0 + x1) / 2, 0.5, "Low",      ha="center", va="center", color="black", fontsize=fontsize*0.95, transform=bar_ax.transAxes)
    bar_ax.text((x1 + x2) / 2, 0.5, "Moderate", ha="center", va="center", color="black", fontsize=fontsize*0.95, transform=bar_ax.transAxes)
    bar_ax.text((x2 + x3) / 2, 0.5, "High",     ha="center", va="center", color="white", fontsize=fontsize*0.95, transform=bar_ax.transAxes)

    # Title
    bar_ax.text(0.0, 1.15, label, ha="left", va="bottom", fontsize=fontsize, transform=bar_ax.transAxes)

# ======================
# Load matrices
# ======================
files = collect_files(dense_dir)
mats = {}
for fp in files:
    try:
        lab = label_from_filename(fp)
        mats[lab] = load_dense(fp)
    except Exception as e:
        warnings.warn(f"Skipping {os.path.basename(fp)}: {e}")

if not mats:
    raise SystemExit("No valid *_dense.csv matrices found.")

# Keep only requested names that exist; drop empties
cols = []
for group in columns:
    present = [s for s in group if s in mats]
    if present:
        cols.append(present)
if not cols:
    raise SystemExit("None of the requested RNAs were found in the matrices.")

# Global color normalization & colormap (for gradient mode)
if color_mode == "gradient":
    vmin, vmax = pij_minmax_over_all(mats, min_pij)
    cmap = cm.get_cmap(cmap_name)
    norm = LogNorm(vmin=vmin, vmax=vmax) if log_colors else Normalize(vmin=vmin, vmax=vmax)
else:
    vmin = min_pij
    vmax = 1.0
    cmap = None
    norm = None

# Bounds for discrete bar (data-driven)
vmin_bar, vmax_bar = pij_minmax_over_all(mats, min_pij)

# Shared X range = longest RNA (1..N_max)
N_max  = max(P.shape[0] for P in mats.values())
x_units = max(1, N_max - 1)

# ======== Figure height to preserve equal aspect in each subplot ========
ncols = len(cols)
approx_col_width_in = fig_width_in / ncols

def row_height_for_rna(n_len, col_w_in):
    radius = 0.5 * max(0, n_len - 1)
    in_per_x = col_w_in / x_units
    return in_per_x * (radius * 1.06)

col_heights = []
for group in cols:
    h_sum = 0.0
    for s in group:
        h_sum += row_height_for_rna(mats[s].shape[0], approx_col_width_in) + col_pad_in
    col_heights.append(h_sum if h_sum > 0 else 1.0)

fig_height_in = max(2.5, max(col_heights))

# ======================
# Build figure with outer GridSpec and inner subgrids
# ======================
fig = plt.figure(figsize=(fig_width_in, fig_height_in))
outer = fig.add_gridspec(nrows=1, ncols=ncols, wspace=0.25)

axes = []
for c, group in enumerate(cols):
    sub = outer[0, c].subgridspec(len(group), 1, hspace=0.35)
    for r, s in enumerate(group):
        ax = fig.add_subplot(sub[r, 0])
        axes.append(ax)

        P = mats[s]
        draw_arcplot(
            P, ax,
            mode=color_mode, norm=norm, cmap=cmap,
            edges=discrete_edges, dcolors=discrete_colors,
            min_p=min_pij, top_k=top_k, lw=line_width
        )

        # Limits + ticks + equal aspect
        n = P.shape[0]
        ymax = 0.5 * (n - 1)
        ax.set_xlim(1, N_max)
        ax.set_ylim(0, max(1.0, ymax * 1.04))
        ax.set_aspect("equal", adjustable="box")

        # X ticks (only bottom axes in each column show labels)
        xticks = np.arange(0, N_max + 1, 300)
        ax.set_xticks(xticks)
        if r == len(group) - 1:
            ax.set_xticklabels([f"{t:,}" for t in xticks], fontsize=label_size)
            ax.set_xlabel("Nucleotide position", fontsize=label_size)
        else:
            ax.set_xticklabels([])

        # y ticks (integers, few)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))

        # Panel label
        ax.text(
            0.02, 0.85, s,
            transform=ax.transAxes,
            fontsize=rna_label_size,
            fontweight="bold",
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", boxstyle="round,pad=0.2"),
        )

# Left-of-figure y-axis label (very left)
fig.text(0.05, 0.5, y_axis_label, rotation=90, va="center", ha="left", fontsize=label_size)

# ---- Legend / Colorbar depending on mode ----
if color_mode == "gradient":
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = fig.colorbar(
        sm, ax=axes, orientation="vertical",
        fraction=0.025, pad=0.02, shrink=0.9, aspect=30
    )
    cbar.set_label(
        "Pairing probability p_ij" + (" (log scale)" if log_colors else ""),
        fontsize=label_size,
    )
else:
    # Discrete: proportional, colorbar-like legend at bottom of the middle column
    mid_col = ncols // 2
    if len(cols[mid_col]) > 0:
        idx_start_of_mid = sum(len(g) for g in cols[:mid_col])
        ref_ax = axes[idx_start_of_mid + len(cols[mid_col]) - 1]  # bottom panel of mid column
    else:
        # Fallback: use the last axis if middle column is empty
        ref_ax = axes[-1]
    e1, e2 = discrete_edges
    add_discrete_colorbar_like(
        fig, ref_ax, e1, e2, discrete_colors,
        vmin=vmin_bar, vmax=vmax_bar,
        label=r"Pairing probability $p_{ij}$",
        log_length=discrete_bar_log_scale,
        fontsize=label_size
    )

# Tighten layout a bit and save
plt.tight_layout()
out_dir = os.path.dirname(out_pdf)
os.makedirs(out_dir, exist_ok=True)
fig.savefig(out_pdf, dpi=300, bbox_inches="tight")
plt.close(fig)

print(f"Saved tiled arcplots PDF:\n- {out_pdf}")
if color_mode == "gradient":
    print(f"Color scale: {cmap_name} | {'LogNorm' if log_colors else 'Linear'} [{vmin:.3g}, {vmax:.3g}]")
else:
    print(
        f"Discrete bands (legend lengths on {'log' if discrete_bar_log_scale else 'linear'} scale): "
        f"[{vmin_bar:.3g}..{discrete_edges[0]:.3g}), "
        f"[{discrete_edges[0]:.3g}..{discrete_edges[1]:.3g}), "
        f"[{discrete_edges[1]:.3g}..{vmax_bar:.3g}]"
    )
