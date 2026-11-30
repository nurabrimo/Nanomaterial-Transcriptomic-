# Code and input data for: Experimental Controls Induce Statistical Dependency in Nanomaterial Transcriptomic Similarity and Supervised Learning

Nura Brimo and Dilek Çökeliler Serdaroğlu

This repository contains code and input data. Figures and analysis results are not included. Result tables are in the Supporting Information of the paper.

## Data
| File in `data/` | Content |
|---|---|
| `census.csv` | 869 GEO series found by the search |
| `labels.csv.gz` | Rule-based labels for 5243 samples in 161 series; `excluded` marks the four series with labeling errors |
| `ml_targets.npz` | Machine-learning data: 255 exposures, 37 descriptors (`X`, `feat`), study names (`series`), and scores for 51 gene programs (`prog`) in ten control splits, for control halves 1 (`YA`) and 2 (`YB`) |
| `ml_programs.csv` | False discovery rate (`q`) of each program; the 24 programs with q < 0.05 were used for machine learning |
| `extraction_A.csv`, `extraction_B.csv` | Two AI extractions of cell mechanics data from nine papers |
| `direct_measurements.csv` | Earlier codes for 18 papers, based on abstracts; used only for comparison in script 46 |
| `EXTRACTION_PROTOCOL.md` | Protocol for the two extractions |

## Code
| Step | Script in `code/` |
|---|---|
| GEO search and download | `41_geo_census.py`, `42_dcc_fetch.py` |
| Sample labels | `47_label.py` |
| Split-control and control-only tests | `48_corpus_leak.py`, `50_theory_null.py` |
| Correction and planted-effect test | `90_corrected_similarity.py` |
| Curated collection | `01`, `02`, `04`, `05`, `20`, `43`, and `45` |
| Module tests (GSE246159) | `40_module_figure_test.py`, `44_module_robust.py` |
| Machine learning | `49_ml_bench.py` |
| Extraction agreement; protein corona | `46_coder_agreement.py`; `34_corona_plus.py` |
| Figures and summary values | `70_fig1_data.py`, `80_si_figures.py`, `91_fig_correction.py`, `figstyle.py`, and scripts whose names start with `fig` |

## Run
Python 3.13.9 was used for the local analyses. Package versions are in `requirements.txt`.

    git clone https://github.com/nurabrimo/Nanomaterial-Transcriptomic-.git
    cd Nanomaterial-Transcriptomic-
    pip install -r requirements.txt
    export NANO_ROOT="$PWD"
    python code/46_coder_agreement.py
    python code/49_ml_bench.py

Scripts 46 and 49 use the included data and write their output to a new `results4/` folder. Script 49 is the full machine-learning benchmark and can take a long time.

The other analysis scripts need public source data, and some also need intermediate files that are not included. Scripts 42, 47, 48, 50, and 90 were run on a computing cluster. Replace `/path/to/nanoatlas` in scripts 42, 48, 50, and 90, and give that folder to script 47 as its argument. Scripts 48, 50, and 90 use `labels.csv.gz`, and script 42 uses `census.csv`; copy these files to that folder. The figure scripts need analysis results, and Figure 1 also needs icons from Bioicons; neither is included. The scripts were run in separate steps and have not been tested as one complete run from raw data. Some comments describe earlier stages of the analysis.

## Public sources
- GEO, searched on November 29, 2026, including GSE246159
- ARCHS4 version 2.5
- Curated nanomaterial collection: https://doi.org/10.5281/zenodo.6425445
- PRIDE: PXD050007 (https://doi.org/10.1002/smll.202311115), PXD053700 (https://doi.org/10.1039/d5na00425j), and PXD041036 (https://doi.org/10.1039/d3en00179b)
- MSigDB gene sets

Please cite the original sources when you reuse data derived from them.

## Limits
Sample labels were made by rules and can contain errors. An artificial-intelligence model (Claude, Anthropic) extracted the cell mechanics data. As of November 30, 2026, a human reader had not checked them. Claude and Claude Science (Anthropic) were also used to write code and run analyses.

## License
No license has been chosen yet, so no reuse rights are granted beyond those allowed by law and GitHub's terms. The authors will add a license. Source data keep their original terms.
