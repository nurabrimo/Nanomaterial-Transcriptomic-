# Data and code for: Experimental Controls Induce Statistical Dependency in Nanomaterial Transcriptomic Similarity and Supervised Learning

Nura Brimo and Dilek Çökeliler Serdaroğlu

## Contents
- `code/`: analysis and figure scripts.
- `results3/`, `results4/`, `lit/`: derived data used by the figures, and the literature extractions with their protocol.
- `Supporting_Data_Sets_S1-S22.xlsx`: Supporting Data Sets with a key to the main columns. It includes GEO accessions and sample labels.
- `icons/`: the 12 icons used in Figure 1, with authors and licenses.
- `figures4/`, `figures_si/`, `acs/`: output folders, empty until the figures are drawn.

## Download

    git clone https://github.com/nurabrimo/Nanomaterial-Transcriptomic-.git
    cd Nanomaterial-Transcriptomic-

## Redraw the figures
The test used Python 3.13.9 on macOS. The package versions are in `requirements.txt`.

    pip install -r requirements.txt
    python run_figures.py

This redraws Figures 1-9, the table of contents graphic, and Figures S1-S10 from the saved results. It does not rerun the analyses. Figure 6c uses saved correlations. With the default macOS drawing backend of Matplotlib, all 20 images matched the manuscript images pixel for pixel. `run_figures.py` uses the Agg backend so that it also works without a display. With Agg, image sizes differ from the manuscript images by a few pixels. Other systems or fonts may also cause small differences.

| Figure | Output file |
|---|---|
| 1 | `figures4/Figure1_workflow` |
| 2 | `figures4/Figure2_law` |
| 3 | `figures4/Figure3_corpus` |
| 4 | `figures4/Figure4_correction` |
| 5 | `figures4/Figure4_similarity_map` |
| 6 | `figures4/Figure5_claims` |
| 7 | `figures4/Figure6_heatmap_radars` |
| 8 | `figures4/Figure7_ml` |
| 9 | `figures4/Figure8_mechanics_corona` |
| Table of contents | `figures4/TOC_ACS_90x40mm` |
| S1-S10 | `figures_si/S1` to `figures_si/S10` |

## Rerun the analyses
The analysis scripts need public source data that are not included. They were run in separate steps and have not been tested as one complete run from raw data. Some intermediate files are also not included. Set the `NANO_ROOT` environment variable to this folder. Scripts 42, 47, 48, 50, and 90 were run on a computing cluster; replace `/path/to/nanoatlas` in scripts 42, 48, 50, and 90, and give that folder to script 47 as its argument. Some comments describe earlier stages of the analysis.

| Step | Script |
|---|---|
| GEO search and download | `41_geo_census.py`, `42_dcc_fetch.py` |
| Sample labels | `47_label.py` |
| Split-control and control-only tests | `48_corpus_leak.py`, `50_theory_null.py` |
| Correction and planted-effect test | `90_corrected_similarity.py` |
| Curated collection | `01`, `02`, `04`, `05`, `20`, `43`, and `45` |
| Module tests (GSE246159) | `40_module_figure_test.py`, `44_module_robust.py` |
| Machine learning | `49_ml_bench.py` |
| Extraction agreement; protein corona | `46_coder_agreement.py`; `34_corona_plus.py` |

## Public sources
- GEO, searched on November 29, 2026, including GSE246159
- ARCHS4 version 2.5
- Curated nanomaterial collection: https://doi.org/10.5281/zenodo.6425445
- PRIDE: PXD050007 (https://doi.org/10.1002/smll.202311115), PXD053700 (https://doi.org/10.1039/d5na00425j), and PXD041036 (https://doi.org/10.1039/d3en00179b)
- MSigDB gene sets (not included; obtain them from MSigDB)

Please also cite the original sources when you reuse data derived from them. Raw source data, full-text articles, and gene-set files are not included.

## Limits
Sample labels were made by rules and can contain errors. An artificial-intelligence model (Claude, Anthropic) extracted the cell mechanics data in `lit/`. As of November 30, 2026, a human reader had not checked them. Claude and Claude Science (Anthropic) were also used to write code and run analyses.

## License
No license has been chosen yet, so no reuse rights are granted beyond those allowed by law and GitHub's terms. The authors will add a license. The icons and source data keep their original licenses and terms. Icon licenses are in `icons/ICON_CREDITS.csv`.
