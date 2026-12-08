#!/usr/bin/env python3
"""Ridge plot of normalized DMS reactivity for each evolved CLN3 RNA.

Reads the processed DMS profiles in
``source_data/02_chemical probing/Processed DMS data`` and draws one smoothed
density curve per RNA, in the same ridge style as fig1h.
"""

import os, re, glob, warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ======================
# Paths
# ======================
# Paths are relative to this script: <repo>/script_final/plotting_script/fig1f/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))

folder = os.path.join(
    repo_root, "source_data", "02_chemical probing", "Processed DMS data"
)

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


# ======================
# Settings
# ======================
# Exclude bases; e.g., [] or ["G"] or ["G","U"]. DMS methylates A and C, so
# G (and U) positions carry little signal.
exclude_nt = ["G"]

react_col = "Norm_profile"

# Display order and fixed colors (identical to fig1h)
rna_order = ["L1", "L2", "L3", "WT", "H1", "H2", "H3"]
color_map = {
    "L1": "#31a355",
    "L2": "#a1da9b",
    "L3": "#e5f5e0",
    "WT": "#999999",
    "H1": "#ccc9e2",
    "H2": "#756bb2",
    "H3": "#55278f",
}
default_color = "#bbbbbb"

# ---- Ridge-plot controls (same conventions as fig1h) ----
# How each ridge curve is estimated:
#   "kde"                -> Gaussian kernel density estimate (scipy)
#   "smoothed_histogram" -> histogram convolved with a Gaussian kernel,
#                           the method used by fig1h
density_method = "kde"

# Bandwidth for density_method == "kde". "scott" and "silverman" are the usual
# rules; a float sets the factor explicitly (smaller = less smoothing).
# Scott's rule is roughly 2-3x wider than the smoothed-histogram sigma below,
# so it renders a smoother curve with softer peaks.
kde_bw_method = "scott"

# Used only when density_method == "smoothed_histogram".
# True gives a smooth ridge curve.
# False gives a lightly smoothed histogram-derived curve.
smooth_density = True

# Number of histogram bins used before smoothing.
bins = 100

# Smoothing amount in units of histogram bins.
sigma_bins = 1.5

# Fraction of the spacing occupied by overlap. Larger values overlap more.
overlap_fraction = 0.65

# Overall height of each ridge.
ridge_height_scale = 1.4

# X-range percentiles. Reactivity has a long right tail, so the top percentile
# is trimmed; use (0, 100) for the full observed range.
x_percentile_range = (0, 99)

# Draw mean and median lines.
show_mean = True
show_median = True

mean_line_style = (0, (1, 1))
mean_line_width = 1.5
median_line_style = "-"
median_line_width = 1.5

# ======================
# Output (saved next to this script)
# ======================
suffix = f"_exclude_{''.join(exclude_nt)}" if exclude_nt else ""
out_pdf = os.path.join(script_dir, f"reactivity_distribution_ridge{suffix}.pdf")
out_png = os.path.join(script_dir, f"reactivity_distribution_ridge{suffix}.png")
out_csv = os.path.join(script_dir, f"reactivity_summary{suffix}.csv")


# ======================
# Helpers
# ======================
def gini_coefficient(x):
    x = np.asarray(x, np.float64)
    x = x[np.isfinite(x)]
    if x.size == 0 or np.all(x == 0):
        return np.nan
    x.sort()
    n = x.size
    cumx = np.cumsum(x)
    return (n + 1 - 2 * np.sum(cumx) / cumx[-1]) / n


def sample_label_from_path(fp):
    """Canonical RNA label for a profile file, e.g. H2_profile.txt -> 'H2'."""
    sample_raw = os.path.basename(fp).split("_")[0]
    return resolve_label(sample_raw)


def load_profiles(folder, pattern="*profile.txt", react_col="Norm_profile", exclude_nt=None):
    paths = sorted(glob.glob(os.path.join(folder, pattern)))
    if not paths:
        warnings.warn(f"No files found matching {pattern} in {folder}")
    data = {}
    rows = []
    for fp in paths:
        try:
            df = pd.read_csv(fp, sep="\t")
        except Exception as e:
            warnings.warn(f"Failed to read {os.path.basename(fp)}: {e}")
            continue
        needed = (react_col, "Sequence")
        if any(c not in df.columns for c in needed):
            warnings.warn(f"{os.path.basename(fp)} missing {needed}; skipping.")
            continue

        s = sample_label_from_path(fp)
        if s is None:
            warnings.warn(
                f"Skipping {os.path.basename(fp)}: not a known RNA in "
                f"{os.path.basename(ed_fasta)}"
            )
            continue

        n_total = len(df)
        if exclude_nt:
            df = df[~df["Sequence"].isin(exclude_nt)]
        vals = df[react_col].to_numpy(float)
        n_after_exclude = vals.size
        vals = vals[np.isfinite(vals)]

        if vals.size:
            data.setdefault(s, []).append(vals)
            rows.append({
                "file": os.path.basename(fp),
                "sample": s,
                "nt_total": int(n_total),
                "nt_after_exclusion": int(n_after_exclude),
                "N": int(vals.size),
                "mean": float(np.mean(vals)),
                "median": float(np.median(vals)),
                "std": float(np.std(vals, ddof=1)) if vals.size > 1 else np.nan,
                "gini": float(gini_coefficient(vals)),
            })
    merged = {s: (np.concatenate(vs) if len(vs) > 1 else vs[0]) for s, vs in data.items()}
    return merged, pd.DataFrame(rows)


def gaussian_kernel(sigma_pixels):
    """Construct a normalized one-dimensional Gaussian kernel."""
    if sigma_pixels <= 0:
        return np.array([1.0])
    kernel_length = max(3, int(np.ceil(6 * sigma_pixels)))
    if kernel_length % 2 == 0:
        kernel_length += 1
    positions = np.arange(kernel_length) - kernel_length // 2
    kernel = np.exp(-0.5 * (positions / sigma_pixels) ** 2)
    kernel /= kernel.sum()
    return kernel


def density_curve(
    values, x_grid, method="kde", bw_method="scott",
    histogram_bins=100, sigma_in_bins=1.5, smooth=True,
):
    """Estimate a probability density from raw values.

    method="kde" places a Gaussian at every observation (bandwidth from
    bw_method). method="smoothed_histogram" interpolates a histogram onto the
    x-grid and convolves it with a Gaussian kernel. Both are normalized to
    area 1 over x_grid.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.zeros_like(x_grid)

    if method == "kde":
        try:
            from scipy.stats import gaussian_kde
        except ImportError as exc:
            raise ImportError(
                "density_method='kde' needs scipy; install scipy or set "
                "density_method='smoothed_histogram'."
            ) from exc
        if np.allclose(values, values[0]):
            return np.zeros_like(x_grid)
        density = gaussian_kde(values, bw_method=bw_method)(x_grid)
        area = np.trapz(density, x_grid)
        return density / area if area > 0 else density

    if method != "smoothed_histogram":
        raise ValueError(
            f"density_method must be 'kde' or 'smoothed_histogram', got {method!r}"
        )

    histogram, edges = np.histogram(
        values, bins=histogram_bins, range=(x_grid.min(), x_grid.max()), density=True
    )
    bin_centers = 0.5 * (edges[:-1] + edges[1:])
    density = np.interp(x_grid, bin_centers, histogram, left=0.0, right=0.0)

    if smooth:
        sigma_pixels = sigma_in_bins * len(x_grid) / histogram_bins
        density = np.convolve(density, gaussian_kernel(sigma_pixels), mode="same")

    area = np.trapz(density, x_grid)
    if area > 0:
        density /= area
    return density


# ======================
# Load & prep
# ======================
sample_to_vals, file_summary = load_profiles(folder, "*profile.txt", react_col, exclude_nt)

present = list(sample_to_vals.keys())
if not present:
    raise SystemExit("No valid profiles processed; nothing to plot.")

ordered = [s for s in rna_order if s in present]
unexpected = sorted(set(present) - set(rna_order))
if unexpected:
    warnings.warn(
        f"Unexpected RNA names found; added after the requested order: {unexpected}"
    )
    ordered += unexpected

if file_summary.shape[0]:
    file_summary = file_summary.sort_values(
        "sample",
        key=lambda col: col.map(
            lambda s: ordered.index(s) if s in ordered else len(ordered)
        ),
    )
    file_summary.to_csv(out_csv, index=False)

# ======================
# Common x-range
# ======================
all_values = np.concatenate([sample_to_vals[s] for s in ordered])
all_values = all_values[np.isfinite(all_values)]
if all_values.size == 0:
    raise SystemExit("All reactivity arrays are empty after filtering.")

lower_percentile, upper_percentile = x_percentile_range
x_min = float(np.percentile(all_values, lower_percentile))
x_max = float(np.percentile(all_values, upper_percentile))

if np.isclose(x_min, x_max):
    padding = 0.1 if x_max == 0 else 0.1 * abs(x_max)
    x_min -= padding
    x_max += padding
else:
    padding = 0.03 * (x_max - x_min)
    x_min -= padding
    x_max += padding

x_grid = np.linspace(x_min, x_max, 800)

# ======================
# Ridge densities
# ======================
densities = []
maximum_density = 0.0
for s in ordered:
    density = density_curve(
        sample_to_vals[s],
        x_grid,
        method=density_method,
        bw_method=kde_bw_method,
        histogram_bins=bins,
        sigma_in_bins=sigma_bins,
        smooth=smooth_density,
    )
    densities.append(density)
    maximum_density = max(maximum_density, float(np.max(density)))

if maximum_density <= 0:
    raise ValueError("All estimated density curves are zero.")

# ======================
# Ridge layout
# ======================
number_of_ridges = len(ordered)
ridge_height = maximum_density * ridge_height_scale
vertical_step = ridge_height * (1.0 - overlap_fraction)

# Reverse offsets so L1 appears at the top and H3 at the bottom.
offsets = np.arange(number_of_ridges)[::-1] * vertical_step

figure_height = max(7, 1 * number_of_ridges)
fig, ax = plt.subplots(figsize=(7.2, figure_height))

# ======================
# Draw ridges
# ======================
for s, density, baseline in zip(ordered, densities, offsets):
    color = color_map.get(s, default_color)
    values = sample_to_vals[s]
    upper_curve = baseline + density

    ax.fill_between(
        x_grid, baseline, upper_curve,
        facecolor=color, alpha=0.75, linewidth=0, zorder=2,
    )
    ax.plot(x_grid, upper_curve, color=color, linewidth=1.2, zorder=3)
    ax.plot(
        [x_min, x_max], [baseline, baseline],
        color="black", linewidth=0.35, alpha=0.25, zorder=1,
    )

    if show_mean:
        mean_x = float(np.mean(values))
        mean_height = float(np.interp(mean_x, x_grid, density))
        ax.plot(
            [mean_x, mean_x], [baseline, baseline + mean_height],
            color="black", linestyle=mean_line_style,
            linewidth=mean_line_width, zorder=5,
        )

    if show_median:
        median_x = float(np.median(values))
        median_height = float(np.interp(median_x, x_grid, density))
        ax.plot(
            [median_x, median_x], [baseline, baseline + median_height],
            color="black", linestyle=median_line_style,
            linewidth=median_line_width, zorder=5,
        )

    # RNA label at the left edge of each ridge
    ax.text(
        x_min, baseline + 0.05 * ridge_height, s,
        ha="left", va="bottom", fontsize=11, fontweight="bold", zorder=6,
    )

# ======================
# Axes & legend
# ======================
ax.set_xlim(x_min, x_max)
ax.set_ylim(offsets[-1] - 0.15 * ridge_height, offsets[0] + 1.1 * ridge_height)
ax.set_yticks([])
ax.set_xlabel("Normalized DMS reactivity")

title_suffix = f" (excluding {', '.join(exclude_nt)})" if exclude_nt else ""
ax.set_title(f"Reactivity distribution across RNAs{title_suffix}")

for side in ("left", "right", "top"):
    ax.spines[side].set_visible(False)
ax.grid(True, axis="x", alpha=0.25, linewidth=0.6)
ax.set_axisbelow(True)

legend_handles = []
if show_mean:
    legend_handles.append(
        plt.Line2D([], [], color="black", linestyle=mean_line_style,
                   linewidth=mean_line_width, label="Mean")
    )
if show_median:
    legend_handles.append(
        plt.Line2D([], [], color="black", linestyle=median_line_style,
                   linewidth=median_line_width, label="Median")
    )
if legend_handles:
    ax.legend(handles=legend_handles, frameon=False, loc="upper right")

fig.tight_layout()
fig.savefig(out_pdf, bbox_inches="tight")
fig.savefig(out_png, dpi=300, bbox_inches="tight")
plt.close(fig)

method_note = (
    f"kde (bandwidth: {kde_bw_method})"
    if density_method == "kde"
    else f"smoothed histogram ({bins} bins, sigma {sigma_bins} bins)"
)
print(f"Plotted {number_of_ridges} RNAs: {', '.join(ordered)}")
print(f"Density method: {method_note}")
print(f"x-range (percentiles {x_percentile_range}): [{x_min:.3g}, {x_max:.3g}]")
print(f"Saved:\n- {out_pdf}\n- {out_png}\n- {out_csv}")
