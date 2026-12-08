# RNA can encode physical information for condensates through structural heterogeneity

This repository contains **only the code** (analysis, RNA design, and figure-generation scripts) associated with the publication. **No source data are included here.** All source data are deposited in Mendeley Data (DOI below) and must be downloaded separately to run the scripts.

## Data availability

The source data needed to run these scripts are hosted on Mendeley Data:

> **Mendeley Data DOI: [10.17632/7p6tpj26n2.1](https://doi.org/10.17632/7p6tpj26n2.1)** (doi pending)

To run the scripts, download the dataset and place the `source_data/` folder at the root of this repository, next to `script_final/`:

```
<this repository>/
├── README.md
├── script_final/
└── source_data/          <- downloaded from Mendeley Data
    ├── 01_evolved RNA/
    ├── 02_chemical probing/
    └── ...
```

No path changes are needed after that. `source_data/` is excluded from version control via `.gitignore`.

`phase_separation_droplets.csv` (the per-droplet table for the in vitro phase separation analysis) is also not included in this repository because of its size. It is available in the Mendeley dataset at `source_data/06_in vitro phase separation/Whi3_CLN3_condensate/phase_separation_droplets.csv`, which is where the plotting scripts read it from.

## Usage notes

All scripts resolve input paths relative to their own location and can be run from any working directory without modifying paths. Figures are saved in the corresponding plotting script directories.

Figure panels were resized for the publication layout without altering the underlying data, axis ranges, scales, or graphical representations.

## Repository structure

```
script_final/
  analysis_script/      Data processing and analysis
  evolution_script/     Genetic algorithm for RNA design
  plotting_script/      Figure-generation scripts (one folder per figure panel)
source_data/            Not included here; download from Mendeley Data (see above)
```

## Source data (Mendeley Data)

- **01_evolved RNA:** Designed CLN3 and luciferase RNA sequences in FASTA format.
- **02_chemical probing:** DMS reactivity profiles, RNAstructure base-pair probabilities (`nodata`: sequence only; `popavg`: DMS-constrained), and derived pairing probability and Shannon entropy tables.
- **03_TIRF microscopy:** Per-punctum intensity and size measurements at 50 nM and 100 nM Whi3 with 1 nM CLN3.
- **04_mass photometry:** Calibrated masses and monomer/dimer/trimer fractions for CLN3 and NanoLuc RNAs.
- **05_ashbya growth rate:** Hyphal growth rates and mean internuclear distances.
- **06_in vitro phase separation:** Whi3–CLN3 and FUS–luciferase condensate images and ImageJ measurements.
- **07_immunofluorescence:** Cell-cycle stage scoring per strain.
- **08_live cell condensate scoring:** Maximum-projection images and condensate morphology scoring.
- **09_live cell condensate movies:** Time-lapse movies of condensate behavior.
- **10_wild isolates simulation:** Sequences and folding statistics (ED, MFE, Shannon entropy) for 1,011 yeast isolates and *Ashbya* CLN3 wild isolates.
- **11_luciferase_assay:** Luminescence measurements and summary statistics.

See `data_inventory.csv` in the Mendeley dataset for which figure panels use each dataset.

## RNA nomenclature

RNA variants are designated L1–L3 (low ensemble diversity), WT (wild type), and H1–H3 (high ensemble diversity). Raw CLN3 data may use ED numbers:

| Label | ED number |
|-------|-----------|
| L1    | ED80      |
| L2    | ED82      |
| L3    | ED118     |
| WT    | ED369     |
| H1    | ED644     |
| H2    | ED674     |
| H3    | ED678     |

The headers in `source_data/01_evolved RNA/CLN3_ED.fasta` (in the Mendeley dataset) define the RNA labels, plotting order, and color assignments used by the scripts.

## Requirements

Python 3.9 with `numpy`, `pandas`, `matplotlib`, `scipy`, and `seaborn`. ViennaRNA is required for the evolution scripts, and ImageJ/Fiji is required for the `.ijm` macros.

## Authors

Code written by Vita Zhang and Ian Seim.

## Citation

If you use this code or data, please cite the publication (full author list and citation to be added upon publication) and the Mendeley Data dataset: https://doi.org/10.17632/7p6tpj26n2.1

## License

The code in this repository is released under the [MIT License](LICENSE). The source data on Mendeley Data are distributed under the license specified on the dataset page.

## Contact

Vita Zhang | [Email](mailto:vita.zhang@duke.edu) | [ORCID](https://orcid.org/0000-0003-0255-8676)
