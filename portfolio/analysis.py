"""Recompute the portfolio figures/statistics from committed derived data.

This module does not read raw EEG, re-run spindle detection, or change
the original research outputs. It verifies the paired study and QC tables.
"""
from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
PREPROC = ROOT / "preprocessed"
FIGURES = ROOT / "portfolio" / "figures"
SUBJECTS = [1, 2, 5, 6, 7, 8, 9, 10, 11, 12]
NIGHTS = {f"ST7{s:02d}{n}" for s in SUBJECTS for n in (1, 2)}
CONDITIONS = ["placebo", "temazepam"]
NAVY = "#173548"
TEAL = "#178579"
GREY = "#9BADB7"
BLUE = "#426B8A"
INK = "#243744"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def paired_summary(pairs):
    """One independent observation per participant, paired across conditions."""
    p, t = pairs[CONDITIONS].to_numpy(dtype=float).T
    require(len(p) == len(SUBJECTS), "Expected 10 paired participants.")
    require(np.isfinite(p).all() and np.isfinite(t).all(), "Missing paired values.")
    require((p > 0).all(), "Relative change requires positive baselines.")
    d = t - p
    return {
        "placebo_median": float(np.median(p)),
        "temazepam_median": float(np.median(t)),
        "median_paired_difference": float(np.median(d)),
        "median_percent_change": float(np.median(100 * d / p)),
        "n_higher": int((d > 0).sum()),
        "n": len(p),
        "wilcoxon_p": float(wilcoxon(t, p, alternative="two-sided", method="exact").pvalue),
    }


def _check_pairs(table):
    require(table.index.is_unique and set(table.index) == set(SUBJECTS), "Unexpected subject IDs.")
    require(set(CONDITIONS).issubset(table.columns), "Missing condition.")
    return table.loc[SUBJECTS, CONDITIONS]


def load_study():
    """Read and cross-check the original 20 nights, without accessing raw EDF."""
    main = pd.read_csv(RESULTS / "spindle_summary_by_night.csv")
    strict = pd.read_csv(RESULTS / "spindle_summary_by_night_strict.csv")
    rms = pd.read_csv(RESULTS / "rms_stats_by_night.csv")
    for tab in (main, strict, rms):
        require(tab.night_id.is_unique and set(tab.night_id) == NIGHTS, "Expected exactly the 20 original nights.")
    # The strict summary contains condition labels supplied by the original raw-data analysis.
    labels = strict[["night_id", "subject", "condition"]]
    nights = main.merge(labels, on="night_id", validate="one_to_one").merge(
        rms[["night_id", "counted min", "kept N2/N3 min"]], on="night_id", validate="one_to_one"
    )
    require((nights["counted min"] >= 60).all(), "Night fails the 60-minute inclusion rule.")
    require(np.allclose(nights["spindles"] / nights["counted min"], nights["density /min"]),
            "Spindle counts and counted minutes disagree.")
    require((nights["counted min"] <= nights["kept N2/N3 min"]).all(), "Counted time exceeds kept time.")
    same_subject = nights.night_id.str[3:5].astype(int)
    require((nights.subject == same_subject).all(), "Night ID and subject labels disagree.")
    pairs = _check_pairs(nights.pivot(index="subject", columns="condition", values="density /min"))
    saved = pd.read_csv(RESULTS / "comparison_per_subject.csv", header=[0, 1], index_col=0)
    saved_pairs = _check_pairs(saved["N2+N3 density (spindles/min)"])
    require(np.allclose(pairs, saved_pairs, atol=0.00051, rtol=0), "Paired density and recorded table disagree.")
    headline = paired_summary(pairs)
    saved_headline = pd.read_csv(RESULTS / "comparison_table.csv").query("role == 'headline'").iloc[0]
    require(np.isclose(headline["placebo_median"], saved_headline["placebo median"], atol=0.0001),
            "Recorded placebo median differs.")
    require(np.isclose(headline["temazepam_median"], saved_headline["temazepam median"], atol=0.0001),
            "Recorded temazepam median differs.")
    require(np.isclose(headline["wilcoxon_p"], saved_headline["Wilcoxon p"], atol=0.0001),
            "Recorded Wilcoxon result differs.")

    qc = []
    for night in sorted(NIGHTS):
        log = json.loads((PREPROC / f"{night}_preprocessing.json").read_text(encoding="utf-8"))
        stages = pd.read_csv(PREPROC / f"{night}_stages.csv")
        require(log["night_id"] == night, "QC log/night ID mismatch.")
        require(np.array_equal(stages.epoch, np.arange(len(stages))), "Epoch indices are not consecutive.")
        require(np.allclose(stages.onset_s, 30 * stages.epoch), "Epoch onset must increment by 30 seconds.")
        nrem = stages.stage.isin([2, 3])
        auto = stages.auto_bad.astype(bool)
        manual = stages.manual_bad.astype(bool)
        kept = stages.stage_final.isin([2, 3])
        require(not (auto & manual).any(), "Automatic and manual rejections should be disjoint.")
        require(not ((auto | manual) & ~nrem).any(), "A rejection is outside N2/N3.")
        require((kept == (nrem & ~(auto | manual))).all(), "Final stage mask is inconsistent.")
        for key, value in [("n2n3_epochs", nrem.sum()), ("auto_rejected", auto.sum()),
                           ("manual_rejected", manual.sum()), ("n2n3_kept", kept.sum())]:
            require(log[key] == int(value), f"QC count mismatch: {night} {key}")
        qc.append({"night_id": night, "N2/N3 epochs": int(nrem.sum()), "auto_rejected": int(auto.sum()),
                   "manual_rejected": int(manual.sum()), "retained": int(kept.sum()),
                   "retained_percent": 100 * kept.sum() / nrem.sum()})
    qc = pd.DataFrame(qc)
    nqc = nights.merge(qc, on="night_id", validate="one_to_one")
    require(np.allclose(nqc["kept N2/N3 min"], nqc.retained / 2), "QC and counted-stage table disagree.")

    # Sensitivity variants were already run on the raw data; recompute paired results from their saved rows.
    sensitivity = pd.read_csv(RESULTS / "sensitivity_per_subject.csv")
    stored_sensitivity = pd.read_csv(RESULTS / "sensitivity.csv").set_index("variant")
    check_rows = []
    for name, group in sensitivity.groupby("variant", sort=False):
        pair = _check_pairs(group.pivot(index="subject", columns="condition", values="density /min"))
        stats = paired_summary(pair)
        recorded = stored_sensitivity.loc[name]
        require(abs(stats["median_percent_change"] - recorded["median % change"]) < 0.15,
                "Sensitivity median change differs beyond rounding tolerance.")
        require(np.isclose(stats["wilcoxon_p"], recorded["p"], atol=0.0001), "Sensitivity p-value differs.")
        # Use published, unrounded-calculation percentages for display, once checked against rounded source rows.
        stats["median_percent_change"] = float(recorded["median % change"])
        check_rows.append({"variant": name, **stats})
    variants = pd.DataFrame(check_rows)
    require(set(variants.variant) == set(stored_sensitivity.index), "Missing sensitivity settings.")

    sigma = pd.read_csv(RESULTS / "sigma_power.csv", header=[0, 1], index_col=0)
    sigma = _check_pairs(sigma["sigma abs µV²/Hz"])
    yasa = _check_pairs(pd.read_csv(RESULTS / "density_yasa.csv").set_index("subject"))
    strict_pairs = _check_pairs(strict.pivot(index="subject", columns="condition", values="density /min"))
    return {"nights": nights, "pairs": pairs, "qc": qc, "headline": headline, "variants": variants,
            "sigma": sigma, "yasa": yasa, "strict": strict_pairs}


def _style(ax):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#E4EBEF", linewidth=0.8)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#D8E2E7")
    ax.tick_params(length=0, labelcolor=INK, labelsize=11)


def _paired(ax, pairs, ylabel, title):
    p, t = pairs[CONDITIONS].to_numpy().T
    s = paired_summary(pairs)
    for a, b in zip(p, t):
        ax.plot([0, 1], [a, b], color=GREY, alpha=.83, lw=1.6, zorder=2)
        ax.scatter([0, 1], [a, b], c=[BLUE, TEAL], s=35, zorder=3, edgecolor="white", linewidth=.6)
    m = [s["placebo_median"], s["temazepam_median"]]
    ax.plot([0, 1], m, color=NAVY, linewidth=2.7, linestyle=(0, (4, 3)), marker="D", markersize=7,
            markerfacecolor="white", markeredgewidth=2, zorder=4, label="Condition median")
    ax.set(xticks=[0, 1], xticklabels=["Placebo", "Temazepam"], xlim=(-.36, 1.36), ylabel=ylabel)
    ax.set_title(title, loc="left", fontweight="bold", fontsize=14, color=NAVY, pad=12)
    _style(ax)
    return s


def density_figure(study):
    pairs = study["pairs"]
    s = study["headline"]
    fig, ax = plt.subplots(figsize=(9, 5.25), facecolor="white")
    fig.subplots_adjust(left=.13, right=.94, top=.76, bottom=.16)
    fig.text(.13, .94, "Spindle density increased in all 10 participants", color=NAVY,
             fontweight="bold", fontsize=19, va="top")
    fig.text(.13, .855, f"{s['placebo_median']:.2f} → {s['temazepam_median']:.2f} spindles/min (condition medians)   |   "
             f"+{s['median_percent_change']:.1f}% median within-person change", color=TEAL, fontsize=12, va="top")
    _paired(ax, pairs, "Detected spindles / minute of N2/N3", "")
    ax.set_ylim(2.9, 7.55)
    ax.legend(loc="upper left", frameon=False, labelcolor=INK, fontsize=10)
    fig.text(.13, .035, "Each line = one participant.  Paired, two-sided Wilcoxon; p = 0.002.  "
             "Source: saved original 20-night analysis.", color="#526672", fontsize=9.5)
    return fig


def sensitivity_figure(study):
    variants = study["variants"]
    labels = ["Original: 1.5 SD, 0.5–2 s, 11–16 Hz", "Threshold: 1.0 SD", "Threshold: 2.0 SD",
              "Maximum duration: 1.3 s", "Frequency band: 12–15 Hz"]
    names = ["main (1.5 SD, ≤2.0 s, 11–16 Hz)", "THRESH_SD 1.0", "THRESH_SD 2.0",
             "max duration 1.3 s", "band 12–15 Hz"]
    vs = variants.set_index("variant").loc[names]
    values = vs["median_percent_change"].to_numpy()
    fig, ax = plt.subplots(figsize=(9, 4.15), facecolor="white")
    fig.subplots_adjust(left=.40, right=.90, top=.75, bottom=.18)
    fig.text(.05, .94, "Changing the detector settings did not reverse the result", color=NAVY,
             fontweight="bold", fontsize=17, va="top")
    fig.text(.05, .85, "Every variant: 10/10 participants increased; paired Wilcoxon p = 0.002.",
             color=TEAL, fontsize=11.5, va="top")
    ax.barh(np.arange(len(values)), values, height=.57, color=[TEAL] + [BLUE] * 4)
    ax.set_yticks(np.arange(len(values)), labels=labels, fontsize=10)
    ax.invert_yaxis()
    ax.set_xlim(0, 48)
    ax.set_xlabel("Median within-person density change (%)", color=INK)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#E4EBEF")
    ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    ax.tick_params(length=0, labelcolor=INK)
    for i, v in enumerate(values):
        ax.text(v+.65, i, f"+{v:.1f}%", va="center", color=INK, fontsize=11, fontweight="bold")
    fig.text(.05, .035, "Each alternative changes one parameter at a time; all use the same 10 participants.",
             fontsize=9.5, color="#526672")
    return fig


def independent_figure(study):
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.9), facecolor="white")
    fig.subplots_adjust(left=.105, right=.95, top=.65, bottom=.17, wspace=.45)
    fig.text(.075, .94, "Two independent analytical checks support the direction", fontsize=17,
             fontweight="bold", color=NAVY, va="top")
    fig.text(.075, .85, "Both checks use the same 10 participants—not an independent cohort.", fontsize=11.5,
             color="#526672", va="top")
    for ax, k, unit, title in [(axs[0], "sigma", "Sigma power (µV²/Hz)", "Welch sigma power"),
                                (axs[1], "yasa", "YASA spindles / minute", "YASA detector")]:
        s = _paired(ax, study[k], unit, title)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=14, color=NAVY, pad=29)
        ax.text(0, 1.025, f"+{s['median_percent_change']:.0f}%  |  {s['n_higher']}/{s['n']} up",
                ha="left", va="bottom", transform=ax.transAxes, fontsize=10.5, color=TEAL)
    fig.text(.075, .035, "Lines = participants; dashed diamonds = condition medians.  Both paired Wilcoxon p = 0.002.",
             color="#526672", fontsize=9.5)
    return fig


def qc_figure(study):
    q = study["qc"]
    retained = 100 * q.retained / q["N2/N3 epochs"]
    fig, ax = plt.subplots(figsize=(9, 4.35), facecolor="white")
    fig.subplots_adjust(left=.125, right=.95, top=.74, bottom=.28)
    fig.text(.125, .94, "Quality control retained most eligible N2/N3 epochs", fontsize=17,
             fontweight="bold", color=NAVY, va="top")
    fig.text(.125, .85, f"{q.retained.sum():,} / {q['N2/N3 epochs'].sum():,} epochs retained "
             f"({100*q.retained.sum()/q['N2/N3 epochs'].sum():.1f}%) after automatic and manual rejection.",
             color=TEAL, fontsize=11.5, va="top")
    ax.bar(np.arange(len(q)), retained, color=BLUE, width=.65)
    ax.set_ylim(0, 100)
    ax.set_ylabel("Percent of N2/N3 epochs retained", color=INK)
    ax.set_xticks(np.arange(len(q)), labels=q.night_id, rotation=60, ha="right", fontsize=8)
    ax.set_yticks([0, 25, 50, 75, 100])
    _style(ax)
    ax.axhline(100, linewidth=.8, color=GREY, linestyle="--")
    return fig


def generate_all(study=None):
    study = load_study() if study is None else study
    FIGURES.mkdir(parents=True, exist_ok=True)
    for name, func in [("density", density_figure), ("sensitivity", sensitivity_figure),
                       ("independent_checks", independent_figure), ("quality_control", qc_figure)]:
        fig = func(study)
        fig.savefig(FIGURES / f"{name}.png", dpi=150, facecolor="white")
        plt.close(fig)
    return study


if __name__ == "__main__":
    study = generate_all()
    print(f"Verified {len(study['nights'])} nights, {int(study['nights'].spindles.sum()):,} detections, "
          f"{len(study['pairs'])} paired participants.")
    print(pd.DataFrame([paired_summary(study[k]) for k in ["pairs", "strict", "yasa", "sigma"]],
                       index=["Original detector", "Strict detector", "YASA", "Sigma power"]).round(4))
