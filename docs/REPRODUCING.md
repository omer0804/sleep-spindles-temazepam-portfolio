# Reproducing the analysis

## 1. Quick start (derived data)

The portfolio contains saved stage masks, extracted candidates, per-night and paired summaries, and figures. No raw EDF recordings are needed for this path.

From the repository root, using Python 3.12:

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
python -m portfolio.analysis
python -m pip install jupyterlab
jupyter lab 00_portfolio_walkthrough.ipynb
```

The script verifies the 20 original nights, checks the saved epoch masks against their QC logs and counted time, recomputes paired statistics, checks the sensitivity tables, and regenerates the four figures in `portfolio/figures/`. The walkthrough uses these same functions. This path reproduces the **derived-data analysis**, not the raw detector itself.

## 2. Full research workflow (raw EEG)

Use a separate environment with `python -m pip install -r requirements-raw.txt`. These are the original workflow's needed packages; this environment and the raw EEG rerun have not been tested as part of the portfolio revision.

Download the [Sleep-EDF Expanded v1.0.0](https://physionet.org/content/sleep-edfx/1.0.0/) Sleep Telemetry recordings and the ST subject spreadsheet from PhysioNet. Keep the original filenames:

```
sleep-edf-temazepam/
  ST-subjects.xls
  sleep-telemetry/
    ST7xxnJ0-PSG.edf
    ST7xxnJ*-Hypnogram.edf
    ...
```

The xx and n above stand for the subject number and night (1 or 2); download both nights for subjects 01, 02, 05–12. Raw records are not committed. Do not change the default `SUBJECT_SET = "original"` in `config.py`.

Use a fresh working copy if rerunning the research notebooks, as they can regenerate results.

- **01_preprocessing.ipynb:** run setup and sections 1–5 for EDF loading and automatic QC. Manual QC (sections 6/6b) is opt-in, requires a Qt MNE browser and is unnecessary when reusing the committed masks. Do not overwrite existing annotations unless intentionally reinspecting them.
- **02_spindle_detection.ipynb:** run setup and sections 7–9 to rebuild the main spindle candidates and summaries. Sections 9b–10g are further method checks, including a strict detector, YASA and a small visual review. Preserve the recorded blind-review scores; do not start a new review unless intended.
- **03_statistics.ipynb:** compute paired statistics; run the later sections for sensitivity and spectral power.
- **04_exploratory_so_coupling.ipynb:** optional follow-up, using the strict detector outputs from notebook 02.

The research notebooks are the original development workflow, including historical notes and outputs, not a clean-room replication. The portfolio walkthrough is the recommended starting point.

## 3. Scope and provenance

Only the original ten participants (20 nights) are included in the completed analysis. A later held-out extension was started but not completed; it is not included as evidence for the result. The original developmental decision log is retained. Intermediate QC plots and the QC table that included an extension participant are preserved under [interim_qc](interim_qc/); the main QC table is limited to the 20 completed nights. The original monolithic workshop notebook is preserved in earlier repository history and in the private development archive.

The public Sleep-EDF source recordings are credited in the [README](../README.md).
