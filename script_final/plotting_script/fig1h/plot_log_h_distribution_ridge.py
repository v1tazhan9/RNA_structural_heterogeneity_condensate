#!/usr/bin/env python3

import os
import re
import glob
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# =============================================================================
# SETTINGS
# =============================================================================

# Paths are relative to this script: <repo>/script_final/plotting_script/fig1h/
script_dir = os.path.dirname(os.path.abspath(__file__))
repo_root = os.path.abspath(os.path.join(script_dir, "..", "..", ".."))

# Input: per-nucleotide Shannon entropy written by
# analysis_script/chemical_probing/compute_shannon_entropy.py
dir_popavg = os.path.join(
    repo_root, "source_data", "02_chemical probing", "entropy_exports_popavg"
)

pattern = "*_nt_entropy.csv"


# =============================================================================
# RNA LABELS, READ FROM THE DESIGN FASTA
# =============================================================================
# The only definition of the ED-number <-> short-label relationship is the
# FASTA header line, e.g. ">CLN3_ED674_H2". Nothing here is hard-coded, so
# H2/H3 can never be swapped by an out-of-date dictionary.
ed_fasta = os.path.join(repo_root, "source_data", "01_evolved RNA", "CLN3_ED.fasta")

# Display order: low ensemble diversity, wild type, high ensemble diversity.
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

COL_INDEX = "nt_index_1based"
COL_ENTROPY = "H_i_bits"

# Output: saved next to this script
out_dir = script_dir

os.makedirs(out_dir, exist_ok=True)

out_csv = os.path.join(
    out_dir,
    "pairwise_entropy_per_nt_long_popavg_only.csv",
)

out_pdf = os.path.join(
    out_dir,
    "pairwise_entropy_distribution_ridge_popavg_only_log1p.pdf",
)

out_png = os.path.join(
    out_dir,
    "pairwise_entropy_distribution_ridge_popavg_only_log1p.png",
)


# =============================================================================
# RIDGE-PLOT CONTROLS
# =============================================================================

# True gives a smooth ridge curve.
# False gives a lightly smoothed histogram-derived curve.
smooth_density = True

# Number of histogram bins used before smoothing.
bins = 100

# Smoothing amount in units of histogram bins.
sigma_bins = 1.5

# Fraction of the spacing occupied by overlap.
# Larger values create more overlap.
overlap_fraction = 0.65

# Overall height of each ridge.
ridge_height_scale = 1.4

# Use the full observed range.
# Change to (0.5, 99.5), for example, to reduce extreme tails.
x_percentile_range = (0, 100)

# Draw mean and median lines.
show_mean = True
show_median = True

# Mean line styling.
mean_line_style = (0, (1, 1))
mean_line_width = 1.5

# Median line styling.
median_line_style = "-"
median_line_width = 1.5

# Whether to plot log1p(entropy) instead of raw entropy.
# The linear values are still kept in the exported CSV.
use_log1p = True


# =============================================================================
# HELPERS
# =============================================================================

def label_from_filename(filepath):
    """
    Extract RNA name from a filename such as:

        L1_per_nt_entropy.csv
        L1_popavg_per_nt_entropy.csv

    The part before the first underscore is resolved against CLN3_ED.fasta,
    so either a short label ('H2') or an ED number ('ed674') works.
    """
    stem = os.path.splitext(os.path.basename(filepath))[0]
    return resolve_label(stem.split("_", 1)[0].strip())


def load_entropy_long(folder):
    """
    Return a long-form DataFrame with columns:

        sample
        nt_index
        entropy_bits
        entropy_bits_log1p
    """
    files = sorted(glob.glob(os.path.join(folder, pattern)))

    if not files:
        raise FileNotFoundError(
            f"No files matching '{pattern}' were found in:\n{folder}"
        )

    tables = []

    for filepath in files:
        try:
            table = pd.read_csv(filepath)

            missing = {
                COL_INDEX,
                COL_ENTROPY,
            } - set(table.columns)

            if missing:
                warnings.warn(
                    f"Skipping {os.path.basename(filepath)} because "
                    f"it is missing columns: {sorted(missing)}"
                )
                continue

            sample = label_from_filename(filepath)

            if sample is None:
                warnings.warn(
                    f"Skipping {os.path.basename(filepath)}: not a known RNA "
                    f"in {os.path.basename(ed_fasta)}"
                )
                continue

            current = pd.DataFrame(
                {
                    "sample": sample,
                    "nt_index": pd.to_numeric(
                        table[COL_INDEX],
                        errors="coerce",
                    ),
                    "entropy_bits": pd.to_numeric(
                        table[COL_ENTROPY],
                        errors="coerce",
                    ),
                }
            )

            current = current.replace(
                [np.inf, -np.inf],
                np.nan,
            ).dropna()

            current = current[
                current["entropy_bits"] >= 0
            ].copy()

            # log1p transform: log(1 + x). Handles zero entropy values
            # without needing an arbitrary epsilon.
            current["entropy_bits_log1p"] = np.log1p(
                current["entropy_bits"]
            )

            current["nt_index"] = current["nt_index"].astype(int)

            if current.empty:
                warnings.warn(
                    f"No valid entropy values in "
                    f"{os.path.basename(filepath)}"
                )
                continue

            tables.append(current)

            print(
                f"{sample}: "
                f"n={len(current):,}, "
                f"mean={current['entropy_bits'].mean():.6f}, "
                f"median={current['entropy_bits'].median():.6f}, "
                f"mean_log1p={current['entropy_bits_log1p'].mean():.6f}, "
                f"median_log1p={current['entropy_bits_log1p'].median():.6f}"
            )

        except Exception as error:
            warnings.warn(
                f"Skipping {os.path.basename(filepath)}: {error}"
            )

    if not tables:
        raise ValueError("No valid entropy tables were loaded.")

    return pd.concat(
        tables,
        ignore_index=True,
    )


def gaussian_kernel(sigma_pixels):
    """
    Construct a normalized one-dimensional Gaussian kernel.
    """
    if sigma_pixels <= 0:
        return np.array([1.0])

    kernel_length = max(
        3,
        int(np.ceil(6 * sigma_pixels)),
    )

    if kernel_length % 2 == 0:
        kernel_length += 1

    positions = np.arange(kernel_length) - kernel_length // 2

    kernel = np.exp(
        -0.5 * (positions / sigma_pixels) ** 2
    )

    kernel /= kernel.sum()

    return kernel


def density_curve(
    values,
    x_grid,
    histogram_bins=100,
    sigma_in_bins=1.5,
    smooth=True,
):
    """
    Estimate a probability density from raw entropy values.

    A histogram is interpolated onto a common x-grid, optionally
    smoothed with a Gaussian kernel, then normalized to area 1.
    """
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]

    if values.size == 0:
        return np.zeros_like(x_grid)

    histogram, edges = np.histogram(
        values,
        bins=histogram_bins,
        range=(x_grid.min(), x_grid.max()),
        density=True,
    )

    bin_centers = 0.5 * (
        edges[:-1] + edges[1:]
    )

    density = np.interp(
        x_grid,
        bin_centers,
        histogram,
        left=0.0,
        right=0.0,
    )

    if smooth:
        sigma_pixels = (
            sigma_in_bins
            * len(x_grid)
            / histogram_bins
        )

        kernel = gaussian_kernel(sigma_pixels)

        density = np.convolve(
            density,
            kernel,
            mode="same",
        )

    area = np.trapz(density, x_grid)

    if area > 0:
        density /= area

    return density


# =============================================================================
# LOAD DATA
# =============================================================================

df = load_entropy_long(dir_popavg)

samples_found = set(df["sample"].unique())

samples_plot = [
    sample
    for sample in rna_order
    if sample in samples_found
]

unexpected_samples = sorted(
    samples_found - set(rna_order)
)

if unexpected_samples:
    warnings.warn(
        "The following unexpected RNA names were found and will be "
        f"added after the requested order: {unexpected_samples}"
    )
    samples_plot.extend(unexpected_samples)

df["sample"] = pd.Categorical(
    df["sample"],
    categories=samples_plot,
    ordered=True,
)

df = df.sort_values(
    ["sample", "nt_index"]
).reset_index(drop=True)

df.to_csv(
    out_csv,
    index=False,
)

print(f"\nSaved long-form entropy table:\n{out_csv}")


# =============================================================================
# PREPARE DISTRIBUTIONS
# =============================================================================

value_col = "entropy_bits_log1p" if use_log1p else "entropy_bits"

entries = []

for sample in samples_plot:
    values = (
        df.loc[
            df["sample"] == sample,
            value_col,
        ]
        .to_numpy(dtype=float)
    )

    values = values[np.isfinite(values)]

    if values.size == 0:
        continue

    entries.append(
        {
            "sample": sample,
            "values": values,
            "mean": float(np.mean(values)),
            "median": float(np.median(values)),
        }
    )

if not entries:
    raise ValueError("No entropy distributions were available to plot.")


# =============================================================================
# COMMON X-RANGE
# =============================================================================

all_values = np.concatenate(
    [entry["values"] for entry in entries]
)

lower_percentile, upper_percentile = x_percentile_range

x_min = float(
    np.percentile(all_values, lower_percentile)
)

x_max = float(
    np.percentile(all_values, upper_percentile)
)

if not np.isfinite(x_min) or not np.isfinite(x_max):
    raise ValueError("The entropy range contains non-finite values.")

if np.isclose(x_min, x_max):
    padding = 0.1 if x_max == 0 else 0.1 * abs(x_max)
    x_min -= padding
    x_max += padding
else:
    padding = 0.03 * (x_max - x_min)
    x_min -= padding
    x_max += padding

x_grid = np.linspace(
    x_min,
    x_max,
    800,
)


# =============================================================================
# CALCULATE RIDGE DENSITIES
# =============================================================================

densities = []
maximum_density = 0.0

for entry in entries:
    density = density_curve(
        entry["values"],
        x_grid,
        histogram_bins=bins,
        sigma_in_bins=sigma_bins,
        smooth=smooth_density,
    )

    densities.append(density)

    maximum_density = max(
        maximum_density,
        float(np.max(density)),
    )

if maximum_density <= 0:
    raise ValueError("All estimated density curves are zero.")


# =============================================================================
# RIDGE LAYOUT
# =============================================================================

number_of_ridges = len(entries)

ridge_height = maximum_density * ridge_height_scale

vertical_step = (
    ridge_height
    * (1.0 - overlap_fraction)
)

# Reverse offsets so L1 appears at the top and H3 at the bottom.
offsets = (
    np.arange(number_of_ridges)[::-1]
    * vertical_step
)

figure_height = max(
    7,    1 * number_of_ridges,
)

fig, ax = plt.subplots(
    figsize=(7.2, figure_height)
)


# =============================================================================
# DRAW RIDGES
# =============================================================================

for entry, density, baseline in zip(
    entries,
    densities,
    offsets,
):
    sample = entry["sample"]
    color = color_map.get(
        sample,
        default_color,
    )

    upper_curve = baseline + density

    ax.fill_between(
        x_grid,
        baseline,
        upper_curve,
        facecolor=color,
        alpha=0.75,
        linewidth=0,
        zorder=2,
    )

    ax.plot(
        x_grid,
        upper_curve,
        color=color,
        linewidth=1.2,
        zorder=3,
    )

    # Optional horizontal baseline.
    ax.plot(
        [x_min, x_max],
        [baseline, baseline],
        color="black",
        linewidth=0.35,
        alpha=0.25,
        zorder=1,
    )

    if show_mean:
        mean_x = entry["mean"]

        mean_height = float(
            np.interp(
                mean_x,
                x_grid,
                density,
            )
        )

        ax.plot(
            [mean_x, mean_x],
            [baseline, baseline + mean_height],
            color="black",
            linestyle=mean_line_style,
            linewidth=mean_line_width,
            zorder=5,
        )

    if show_median:
        median_x = entry["median"]

        median_height = float(
            np.interp(
                median_x,
                x_grid,
                density,
            )
        )

        ax.plot(
            [median_x, median_x],
            [baseline, baseline + median_height],
            color="black",
            linestyle=median_line_style,
            linewidth=median_line_width,
            zorder=5,
        )


# =============================================================================
# AXES AND LABELS
# =============================================================================

ax.set_xlim(
    x_min,
    x_max,
)

ax.set_ylim(
    offsets[-1] - 0.15 * ridge_height,
    offsets[0] + 1.1 * ridge_height,
)

ax.set_yticks(offsets)

ax.set_yticklabels(
    [entry["sample"] for entry in entries]
)

x_label = (
    "log(1 + per-nucleotide Shannon entropy), bits"
    if use_log1p
    else "Per-nucleotide Shannon entropy (bits)"
)

ax.set_xlabel(x_label)

ax.set_ylabel("")

ax.set_title(
    "Distribution of per-nucleotide Shannon entropy"
)

# Remove unnecessary borders.
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_visible(False)

ax.tick_params(
    axis="y",
    length=0,
)

# Add a compact line-style key.
legend_handles = []

if show_median:
    median_handle = plt.Line2D(
        [0],
        [0],
        color="black",
        linestyle=median_line_style,
        linewidth=median_line_width,
        label="Median",
    )
    legend_handles.append(median_handle)

if show_mean:
    mean_handle = plt.Line2D(
        [0],
        [0],
        color="black",
        linestyle=mean_line_style,
        linewidth=mean_line_width,
        label="Mean",
    )
    legend_handles.append(mean_handle)

if legend_handles:
    ax.legend(
        handles=legend_handles,
        frameon=False,
        loc="upper right",
    )

fig.tight_layout()

fig.savefig(
    out_pdf,
    bbox_inches="tight",
)

fig.savefig(
    out_png,
    dpi=300,
    bbox_inches="tight",
)

plt.show()
plt.close(fig)

print(f"\nSaved ridge plot:\n{out_pdf}")
print(f"{out_png}")