# Temazepam and sleep spindles (Sleep-EDF telemetry)

Does one night of temazepam, compared with placebo, change sleep spindles?

**Main completed analysis (10 paired subjects):** median N2/N3 spindle density increased from 4.54 to 6.11 spindles/min; all 10 subjects showed an increase (paired Wilcoxon, p = 0.002). See [the results table](results/comparison_table.csv) and [the decision log](DECISIONS.md) for the detector checks and limitations. This is a small research sample, not a clinical conclusion.

- Data: Sleep-EDF Expanded, sleep telemetry subset (PhysioNet). Not in this repo; put it in `sleep-edf-temazepam/`.
- Channel: Fpz-Cz (main), Pz-Oz (check only).
- Main outcome: spindle density in N2+N3, paired Wilcoxon, 10 subjects.
- Code, run in order (each notebook reads the files the previous one saved):
  - `config.py`: every setting and shared function, in one place
  - `01_preprocessing.ipynb`: raw EDF to clean N2/N3 stage vectors (saves `preprocessed/`)
  - `02_spindle_detection.ipynb`: RMS detector and its checks (saves `results/spindles.csv`)
  - `03_statistics.ipynb`: placebo vs temazepam, robustness, sigma power, sensitivity
  - `04_exploratory_so_coupling.ipynb`: preliminary spindle-slow oscillation coupling
- `archive/`: the single notebook used for the workshop presentation.
- Analysis decisions and their sources: `DECISIONS.md`.

## Reproducing the analysis

Download the Sleep-EDF Expanded sleep-telemetry files and subject spreadsheet from PhysioNet into the `sleep-edf-temazepam/` directory. Install the Python dependencies used by the notebooks (MNE-Python, NumPy, pandas, SciPy, Matplotlib, IPython, Jupyter, xlrd and YASA for the optional detector comparison). The portfolio copy defaults to the completed original sample (`SUBJECT_SET = "original"` in `config.py`); the planned holdout remains documented and is not presented as a completed confirmatory test. Saved notebook outputs include intermediate runs; the committed `results/` tables are the reference for the completed analysis.

This public portfolio snapshot retains the source notebooks, derived data, figures and research decision log; the original development history is kept separately.

## Contributors

- **Omer Aharonovich** — original EEG workshop project and subsequent independent extensions.
- **[Chloe Cook](https://github.com/chlo3cook)** — collaborator on the original EEG workshop project, including manual EEG artifact annotation and preprocessing.

The project began as a collaborative final project of an EEG workshop (MNE-Python) at Bar-Ilan University. Subsequent extensions were carried out by Omer.

## Data and citation

This project uses the [Sleep-EDF Database Expanded, version 1.0.0](https://physionet.org/content/sleep-edfx/1.0.0/) (sleep telemetry subset), contributed by Bob Kemp and distributed by **PhysioNet** under the [Open Data Commons Attribution License v1.0](https://physionet.org/content/sleep-edfx/view-license/1.0.0/). Dataset DOI: [10.13026/C2X676](https://doi.org/10.13026/C2X676).

The original recordings are not included. The preprocessing annotations, extracted measurements, tables and figures are derived from the public dataset. The original dataset and its authors are credited below; the data license applies to the source data.

Citations (dataset, original publication and PhysioNet's requested standard citation):

- Kemp, B., Zwinderman, A. H., Tuk, B., Kamphuisen, H. A. C., & Oberyé, J. J. L. (2000). Analysis of a sleep-dependent
  neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Transactions on Biomedical Engineering*, 47(9), 1185-1194. https://doi.org/10.1109/10.867928
- Kemp, B. Sleep-EDF Database Expanded (version 1.0.0). PhysioNet. https://doi.org/10.13026/C2X676
- Pollard, T., Moody, B. E., Lehman, L., Gow, B., Fernandes, C., Xie, C., Johnson, A., Mark, R. G., & Heldt, T. (2026).
  PhysioNet as a global platform for biomedical research. *Nature Health*. https://doi.org/10.1038/s44360-026-00096-z
