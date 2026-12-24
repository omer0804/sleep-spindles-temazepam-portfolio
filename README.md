# How temazepam changes sleep spindle density

An end-to-end EEG data analysis project using the public Sleep-EDF telemetry dataset. The question: **does spindle activity change after one night of temazepam compared with placebo in the same participants?**

**10 participants · 20 nights · 29,670 candidate spindle detections · Python / Jupyter / MNE**

![Paired sleep spindle density for ten participants](portfolio/figures/density.png)

Spindle density increased from a median of **4.54 to 6.11 events per minute** in N2/N3 sleep. The median within-person increase was **31.5%**, and all ten participants showed an increase (two-sided paired Wilcoxon, p = 0.002).

This is a small, exploratory research sample; it is not a clinical conclusion or a validated clinical detector.

## Research approach

The Sleep-EDF telemetry recordings come from a double-blind crossover study. Each participant contributed one placebo night and one temazepam night. We analyzed the completed original cohort of ten participants, using frontal EEG (Fpz–Cz, 100 Hz) and the sleep-stage annotations.

1. **Prepare the EEG.** Apply a 0.3–35 Hz FIR filter, select N2/N3 epochs, reject artifacts automatically and inspect remaining eligible epochs visually. The saved masks retain 94.7% of the eligible epochs.
2. **Extract spindle candidates.** Filter to 11–16 Hz, calculate a 100 ms RMS envelope, detect threshold crossings, merge gaps shorter than 0.5 s and retain events lasting 0.5–2 s.
3. **Compare conditions.** Normalize detections by eligible counted time, then compare paired participant-level densities using a Wilcoxon signed-rank test. Individual detections are not treated as independent samples.
4. **Challenge the result.** Vary detector parameters, compare with YASA and sigma power, and examine candidate detections visually.

![Example EEG filtering and RMS envelope](results/sigma_rms_example.png)

A key analytical decision was to use **one threshold per participant for both nights**. The threshold uses the average of the two nights' RMS means and standard deviations (mean + 1.5 SD). This avoids redefining the baseline separately for each condition and potentially normalizing away the very change we want to measure.

## Robustness and limitations

![Sensitivity to threshold, duration and frequency band](portfolio/figures/sensitivity.png)

| Analysis | Median placebo | Median temazepam | Median paired % change |
| --- | ---: | ---: | ---: |
| Original detector (events/min) | 4.54 | 6.11 | +31.5% |
| Stricter detector (events/min) | 3.41 | 4.75 | +35.7% |
| YASA (events/min) | 3.06 | 4.68 | +49.8% |
| Sigma power (µV²/Hz) | 3.43 | 4.14 | +22.6% |

![Paired changes in sigma power and YASA spindle density](portfolio/figures/independent_checks.png)

All four analyses show an increase in all ten participants (paired Wilcoxon p = 0.002 in each). These are complementary checks on the **same** cohort, not independent replication.

The original amplitude-based detector is imperfect: approximately one third of candidates in a small blind visual review by one non-expert rater were doubtful. An A7-feature filter attenuated the density effect (7/10 increased, p = 0.084); its local baseline may partly remove sustained sigma changes. The stricter detector was selected after examining the original sample. No held-out replication was completed. The follow-up slow-oscillation/spindle coupling analysis was exploratory and did not establish a change in coupling.

See the [research decision log](DECISIONS.md) for the full record, including unsuccessful approaches.

## Explore the project

**Start here:** [Portfolio walkthrough](00_portfolio_walkthrough.ipynb) — a short, executable Jupyter notebook that checks the committed derived data, reconstructs the paired statistics and displays the figures. It does not require downloading the raw EEG.

| Notebook | Purpose |
| --- | --- |
| [01 · Preprocessing](01_preprocessing.ipynb) | EDF loading, sleep stages, filtering, automatic and manual artifact rejection |
| [02 · Spindle detection](02_spindle_detection.ipynb) | RMS detector, threshold selection and detector validation |
| [03 · Statistics](03_statistics.ipynb) | Paired comparison, robustness and spectral power |
| [04 · Exploratory coupling](04_exploratory_so_coupling.ipynb) | Slow-oscillation coupling, exploratory follow-up |

The original research notebooks require the raw public EEG files; their shared settings live in [config.py](config.py). The [results table](results/comparison_table.csv) contains the main and secondary outcomes.

To reproduce the portfolio statistics and figures from the committed data:

```bash
python -m pip install -r requirements.txt
python -m portfolio.analysis
```

For notebook setup, full raw-data instructions and scope, see [Reproducing the analysis](docs/REPRODUCING.md).

## Contributors

- **Omer Aharonovich** — research question, analytical design, detector development, Python analysis and subsequent independent extensions.
- **[Chloe Cook](https://github.com/chlo3cook)** — collaborator on the original EEG workshop project, including manual EEG artifact annotation and preprocessing.

Originally developed as a collaborative final project in the EEG Analysis in Python workshop at Bar-Ilan University (December 2026).

## Data and citation

This project uses the [Sleep-EDF Database Expanded, version 1.0.0](https://physionet.org/content/sleep-edfx/1.0.0/) (sleep telemetry subset), contributed by Bob Kemp and distributed by **PhysioNet** under the [Open Data Commons Attribution License v1.0](https://physionet.org/content/sleep-edfx/view-license/1.0.0/). Dataset DOI: [10.13026/C2X676](https://doi.org/10.13026/C2X676).

The original recordings are not included. The preprocessing annotations, extracted measurements, tables and figures are derived from the public dataset. The original dataset and its authors are credited below; the data license applies to the source data.

Citations (dataset, original publication and PhysioNet's requested standard citation):

- Kemp, B., Zwinderman, A. H., Tuk, B., Kamphuisen, H. A. C., & Oberyé, J. J. L. (2000). Analysis of a sleep-dependent
  neuronal feedback loop: the slow-wave microcontinuity of the EEG. *IEEE Transactions on Biomedical Engineering*, 47(9), 1185-1194. https://doi.org/10.1109/10.867928
- Kemp, B. Sleep-EDF Database Expanded (version 1.0.0). PhysioNet. https://doi.org/10.13026/C2X676
- Pollard, T., Moody, B. E., Lehman, L., Gow, B., Fernandes, C., Xie, C., Johnson, A., Mark, R. G., & Heldt, T. (2026).
  PhysioNet as a global platform for biomedical research. *Nature Health*. https://doi.org/10.1038/s44360-026-00096-z
