# Reference-anchored diagnostics of single-cell geometry and native allocation coherence

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22914408.svg)](https://doi.org/10.5281/zenodo.22914408)

Analysis code and saved results of the study of the same title. It asks how graph construction, chance expectations, reference choice and allocation baselines change the interpretation of geometric preservation scores for single-cell representations.

The archive, [doi:10.5281/zenodo.22914408](https://doi.org/10.5281/zenodo.22914408), also holds the large arrays. The objects analysed are fixed computational objects, not independent biological replicates.

## Contents

| Path | Contents |
| --- | --- |
| `figures/`, `tables/` | Twelve vector figures (one with an editable SVG source) and the table sources of the article |
| `scripts/` | Scorers, analysis drivers and figure builders |
| `validation/` | Independent decimal oracle, 19 numerical tests and the validation protocol for the identity-explicit scorer |
| `evidence/measurement-inventory/` | Stored calibration results and synthetic arrays, the score inventory and the native-allocation null |
| `evidence/scale-correspondence/` | The 24 matched candidate and reference arrays with checksums, protocol and sensitivity results |
| `evidence/paired-grid-permutation/`, `evidence/robustness-audit/` | Paired grid contrasts, 999-draw permutation streams and independent numerical checks |
| `evidence/raag-v3/` | Reports of the identity-explicit scorer: fixture validation and the remeasurement of all 444 stored batteries |
| `evidence/spatial-reference-20261009/`, `evidence/diversity-20261009/` | Protocols and saved scores for the tissue-section and blood objects, and the coordinate views plotted in the article |
| `evidence/followup-20261010/` | Chance correction, reference-aware component statistics, graded calibration, coherence baselines and refits, with the regenerated representation arrays |
| `evidence/ties-trajectory-20261011/` | Tie sensitivity of tissue references and the diagnosis of the official trajectory metric |


## Reproduce

Python 3 with NumPy, SciPy, pandas and scikit-learn runs everything below except where noted; the pinned versions are in `requirements.txt`. All commands run from the repository root. No optimizer update, GPU or network access is used unless stated.

```bash
# numerical tests of the identity-explicit scorer against the decimal oracle
python3 -m unittest validation.test_raag_v3

# replay all 36 RAAG calibration rows from stored arrays (fresh receipt directory)
python3 scripts/replay_saved_calibration.py --output-dir tmp/calibration-replay-01

# fixed-object checks on the 24 stored objects
python3 scripts/paired_grid_permutation.py
python3 scripts/robustness_check.py
python3 scripts/tied_graph_probe.py
python3 scripts/scale_correspondence.py

# tissue-reference ties (about five minutes) and the official trajectory diagnosis (about two minutes)
python3 evidence/ties-trajectory-20261011/scripts/tie_sensitivity.py
python3 evidence/ties-trajectory-20261011/scripts/trajectory_diagnosis.py     # needs scanpy and scib 1.1.7

# figures
python3 scripts/build_architecture.py && /usr/bin/python3 scripts/render_schematic.py figures/architecture.svg figures/architecture.pdf
Rscript scripts/build_figures.R
Rscript scripts/build_followup_figures.R
```

The fixed-object scripts verify input checksums before computing and overwrite only their own result files. Plotting needs R with ggplot2, gridExtra, gtable, jsonlite and Cairo; the SVG conversion needs PyGObject, librsvg and Cairo and uses `/usr/bin/python3` unless `SVG_PYTHON` names another interpreter. Figure text is Arial.

Scripts that read raw expression data or retrain scVI and UMAP take their input locations from environment variables (`RAAG_SPATIAL_DATA`, `RAAG_SPATIAL_EXTERNAL`, `RAAG_PBMC3K_ARCHIVE`); the expected folder layouts, the GPU requirement and the two vendored files of the synthetic fixture generator are described in `evidence/followup-20261010/README.md`. The saved outputs of those scripts are included, so the figures and tables do not need the raw data.

The two drivers of the identity-explicit scorer start only with a run receipt; see `evidence/raag-v3/README.md`.

## What is not included

The count matrices of the cited public datasets are available from their sources (`NOTICE.md`). The complete expression caches of the four stored backgrounds and the remaining latent files of the historical inventory are not distributed.

## Rights

Software: MIT. Figures and generated results: CC BY 4.0. Source-study data, labels, annotations and other third-party materials keep their original terms. See `LICENSE`, `LICENSE-MIT`, `LICENSE-CC-BY-4.0` and `NOTICE.md`.
