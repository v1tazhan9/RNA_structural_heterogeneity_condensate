import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# ============================================================
# USER SETTINGS
# ============================================================

# Paths are relative to this script: <repo>/script_final/plotting_script/fig1c/
SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[2]

# Per-isolate ensemble statistics for the 1011 yeast genomes
BASE_DIR = REPO_ROOT / "source_data" / "10_wild isolates simulation" / "Yeast1000" / "SE"

GENES = [
    "TEF1",
    "CLN3",
    "THP1"
]

# Output is written next to this script
OUTPUT_FILE = SCRIPT_DIR / "three_gene_NED_SE_variance.pdf"

# Reproducible jitter
RNG = np.random.default_rng(42)

# ============================================================
# LOAD DATA
# ============================================================

all_data = []

for gene in GENES:

    csv_file = BASE_DIR / f"{gene}_1011_ED.csv"

    df = pd.read_csv(csv_file)

    df = df.dropna(
        subset=["ED", "length", "avg_SE"]
    )

    df = df[df["length"] > 0].copy()

    # Normalized Ensemble Diversity
    df["NED"] = df["ED"] / df["length"]

    df["gene"] = gene

    all_data.append(
        df[["gene", "NED", "avg_SE"]]
    )

data = pd.concat(
    all_data,
    ignore_index=True
)

# ============================================================
# SUMMARY
# ============================================================

ned_summary = (
    data.groupby("gene")["NED"]
    .agg([
        "count",
        "mean",
        "std",
        "var",
        "median"
    ])
    .reindex(GENES)
)

ned_summary["CV"] = (
    ned_summary["std"] /
    ned_summary["mean"]
)

se_summary = (
    data.groupby("gene")["avg_SE"]
    .agg([
        "count",
        "mean",
        "std",
        "var",
        "median"
    ])
    .reindex(GENES)
)

se_summary["CV"] = (
    se_summary["std"] /
    se_summary["mean"]
)

print("\nNED summary:")
print(ned_summary)

print("\navg_SE summary:")
print(se_summary)

# ============================================================
# COLORS
# ============================================================

palette = {
    "TEF1": "#2A9D8F",
    "CLN3": "#F26B38",
    "THP1": "#6178B8"
}

# ============================================================
# PLOT
# ============================================================

fig, axes = plt.subplots(
    1,
    2,
    figsize=(10, 5),
    gridspec_kw={"wspace": 0.28}
)

# ============================================================
# FUNCTION FOR EACH PANEL
# ============================================================

def make_plot(ax, y, ylabel, title):

    # --------------------------------------------------------
    # Violin
    #
    # White interior
    # Colored outline
    # Same max width for every violin, regardless of
    # sample size or density (density_norm="width")
    # --------------------------------------------------------

    sns.violinplot(
        data=data,
        x="gene",
        y=y,
        order=GENES,
        inner=None,
        cut=0,

        # Controls maximum overall violin width
        width=0.85,

        # "width" forces every violin to the same max width;
        # only the internal shape reflects density, not the
        # overall footprint (use "area" instead if you want
        # width to scale with sample size/density again)
        density_norm="width",

        linewidth=1.2,
        color="white",
        saturation=1,
        ax=ax
    )

    # --------------------------------------------------------
    # Color violin outlines individually
    # --------------------------------------------------------

    for i, gene in enumerate(GENES):

        violin = ax.collections[i]

        violin.set_facecolor("white")
        violin.set_edgecolor(
            palette[gene]
        )
        violin.set_linewidth(1.2)

    # --------------------------------------------------------
    # Plot ALL individual points
    #
    # Black points
    # Controlled horizontal jitter
    # --------------------------------------------------------

    for i, gene in enumerate(GENES):

        values = (
            data.loc[
                data["gene"] == gene,
                y
            ]
            .dropna()
            .values
        )

        # Horizontal jitter
        x = (
            i +
            RNG.uniform(
                -0.20,
                0.20,
                size=len(values)
            )
        )

        ax.scatter(
            x,
            values,

            # Small black points
            s=5,
            color="black",

            # Slight transparency to avoid overwhelming
            # the violin
            alpha=0.40,

            linewidths=0,

            zorder=3
        )

    # --------------------------------------------------------
    # Thin box plot INSIDE violin
    # --------------------------------------------------------

    sns.boxplot(
        data=data,
        x="gene",
        y=y,
        order=GENES,

        # Thin box
        width=0.08,

        # Points already shown
        showfliers=False,

        # White interior
        boxprops={
            "facecolor": "white",
            "edgecolor": "black",
            "linewidth": 1.0,
            "zorder": 10
        },

        # Median
        medianprops={
            "color": "black",
            "linewidth": 1.8,
            "zorder": 11
        },

        # Whiskers
        whiskerprops={
            "color": "black",
            "linewidth": 0.9,
            "zorder": 10
        },

        # Caps
        capprops={
            "color": "black",
            "linewidth": 0.9,
            "zorder": 10
        },

        ax=ax
    )

    # --------------------------------------------------------
    # Formatting
    # --------------------------------------------------------

    ax.set_xlabel("")

    ax.set_ylabel(
        ylabel,
        fontsize=11
    )

    ax.set_title(
        title,
        fontsize=13,
        pad=8
    )

    ax.set_xticklabels(
        GENES,
        fontsize=11,
        fontstyle="italic"
    )

    # Remove unnecessary borders
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.tick_params(
        axis="both",
        which="major",
        labelsize=10
    )


# ============================================================
# NED PANEL
# ============================================================

make_plot(
    axes[0],
    y="NED",
    ylabel="Normalized Ensemble Diversity (ED / length)",
    title="NED"
)

# ============================================================
# avg_SE PANEL
# ============================================================

make_plot(
    axes[1],
    y="avg_SE",
    ylabel="Average Shannon Entropy",
    title="Average SE"
)

# ============================================================
# SAVE
# ============================================================

plt.tight_layout()

plt.savefig(
    OUTPUT_FILE,
    bbox_inches="tight",
    dpi=600
)

print(f"\nSaved: {OUTPUT_FILE}")

plt.show()