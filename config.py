"""Shared settings and functions for the spindle project. Every notebook starts with: from config import *"""
import json, datetime
from pathlib import Path
import numpy as np, pandas as pd, matplotlib.pyplot as plt, mne
from mne.time_frequency import psd_array_welch
from scipy.stats import wilcoxon
mne.set_log_level("WARNING")

PROJECT = Path(__file__).resolve().parent

# ======== Settings: every analysis choice in one place (see DECISIONS.md) ========
DATA = PROJECT / "sleep-edf-temazepam" / "sleep-telemetry"
SUBJECTS_XLS = PROJECT / "sleep-edf-temazepam" / "ST-subjects.xls"
ORIGINAL = [1, 2, 5, 6, 7, 8, 9, 10, 11, 12]          # analysed first; detector choices were made on these
HOLDOUT = [4, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 24]   # pre-registered held-out replication (DECISIONS.md, 2026-12-07)
SUBJECT_SET = "original"                                # "original" | "holdout" | "all"
SUBJECTS = {"original": ORIGINAL, "holdout": HOLDOUT, "all": sorted(ORIGINAL + HOLDOUT)}[SUBJECT_SET]
# Each subject set writes to its own results folder, so the original results are never overwritten
RESULTS = PROJECT / "results" if SUBJECT_SET == "original" else PROJECT / "results" / SUBJECT_SET
RESULTS.mkdir(parents=True, exist_ok=True)

# Cells marked %%original_only (method validation: blind check, A7, YASA, demos) run only on the original set.
# The held-out set uses the frozen pipeline and skips them (DECISIONS.md, 2026-12-07).
try:
    from IPython import get_ipython
    def _original_only(line, cell):
        if SUBJECT_SET == "original":
            get_ipython().run_cell(cell)
        else:
            print(f"Skipped for subject set '{SUBJECT_SET}': validation was done on the original subjects.")
    if get_ipython() is not None:
        get_ipython().register_magic_function(_original_only, magic_kind="cell", magic_name="original_only")
except ImportError:
    pass
PREPROC = PROJECT / "preprocessed"; PREPROC.mkdir(exist_ok=True)

MAIN_CH = "EEG Fpz-Cz"                       # every measurement comes from this channel
CHANNEL_TYPES = {"EOG horizontal": "eog", "EMG submental": "emg", "Marker": "misc"}

# --- staging -------------------------------------------------------------------------------
EPOCH_S = 30.0                               # imposed by the R&K scoring
STAGE_CODES = {"Sleep stage W": 0, "Sleep stage 1": 1, "Sleep stage 2": 2,
               "Sleep stage 3": 3, "Sleep stage 4": 3,     # R&K 3+4 -> N3 (AASM 2007)
               "Sleep stage R": 4}                          # anything else -> -1 (excluded)
STAGE_NAMES = {0: "W", 1: "N1", 2: "N2", 3: "N3", 4: "REM", -1: "bad"}
NREM = (2, 3)                                # stages analysed (Mölle 2002)

# --- filters: all FIR, zero phase -----------------------------------------------------------
FILTER_KW = dict(method="fir", phase="zero", fir_design="firwin", fir_window="hamming")
BROAD_BAND = (0.3, 35.0)                     # cleaning filter (AASM 2007)
SPINDLE_BAND = (11.0, 16.0)                  # AASM spindle definition
SPINDLE_BAND_SENS = (12.0, 15.0)             # Mölle 2002 exact band (sensitivity check)
SPINDLE_TRANS_HZ = 2.0                       # transition width each side (Mölle 2002)
SO_LOWPASS_HZ = 4.0                          # slow-oscillation signal = cleaned signal low-passed (Mölle 2002)
SO_TRANS_HZ = 2.0                            # -3 dB at 4.75 Hz, stopped by 6 Hz (Mölle 2002)

# --- spindle detector -------------------------------------------------------------------------
RMS_WINDOW_S = 0.1                           # Mölle 2002
THRESH_SD = 1.5                              # ours: threshold = mean + k*SD of the RMS envelope, per subject
SPINDLE_DUR_S = (0.5, 2.0)                   # min AASM; max ours (Mölle used 1.3 s)
MERGE_GAP_S = 0.5                            # ours
EDGE_SD = 1.0                                # Nir 2011: two-threshold detector (9c), start/end where RMS < mean + 1 SD
STRICT_SD = 3.0                              # strict detector (10g): detection at mean + 3 SD (Andrillon/Nir et al. 2011, global NREM baseline)
STRICT_EDGE_SD = 0.5                         # strict detector (10g): edges at mean + 0.5 SD (Ray et al. 2015 used Z = 0.5 on a local 60 s z; here per subject, both nights)

# --- slow-oscillation half-waves --------------------------------------------------------------
SO_HALFWAVE_S = (0.125, 1.0)                 # Mölle 2002; amplitude criterion set per subject later

# --- artifact rejection, per 30-s epoch ------------------------------------------------------
P2P_MAX_UV = 500                             # ours (pilot)
FLAT_SD_UV = 1.0                             # ours
HF_BAND = (20.0, 35.0)                       # ours: muscle / arousal power
HF_Z_MAX = 3.0                               # ours: robust z within each night's N2/N3
SFREQ = 100.0                                # every ST recording (checked in notebook 01, section 2)
SEED = 0                                     # random draws for figures
NIGHTS = [f"ST7{s:02d}{n}" for s in SUBJECTS for n in (1, 2)]

# ======== Subject table, night assignment, loader ========
subjects = pd.read_excel(SUBJECTS_XLS, header=None, skiprows=2).iloc[:, :7]
subjects.columns = ["subject", "age", "sex", "placebo_night", "placebo_lights_off",
                    "temazepam_night", "temazepam_lights_off"]
subjects = subjects.dropna(subset=["subject"]).astype(
    {"subject": int, "age": int, "placebo_night": int, "temazepam_night": int})
subjects["sex"] = subjects["sex"].map({1: "M", 2: "F"})


def night_id(subject, cond):
    """'placebo' or 'temazepam' -> the 6-character night ID, e.g. ST7052."""
    row = subjects.loc[subjects.subject == subject].iloc[0]
    n = row.placebo_night if cond == "placebo" else row.temazepam_night
    return f"ST7{subject:02d}{int(n)}"


def edf_start(path):
    """Start date + time from the EDF header (bytes 168-184)."""
    with open(path, "rb") as f:
        h = f.read(184).decode("ascii")
    return h[168:176] + " " + h[176:184]


def load_night(nid):
    psg = DATA / f"{nid}J0-PSG.edf"
    hyps = sorted(DATA.glob(f"{nid}J*-Hypnogram.edf"))   # scorer initial varies
    assert len(hyps) == 1, f"{nid}: expected 1 hypnogram, found {[h.name for h in hyps]}"
    hyp = hyps[0]
    assert edf_start(psg) == edf_start(hyp), \
        f"{nid}: PSG starts {edf_start(psg)}, hypnogram starts {edf_start(hyp)}"
    raw = mne.io.read_raw_edf(psg, preload=True, infer_types=False, verbose="error")
    raw.set_channel_types(CHANNEL_TYPES, on_unit_change="ignore")
    ann = mne.read_annotations(hyp)
    raw.set_annotations(ann, emit_warning=False)
    return raw, ann

# ======== Stage vector ========
def stage_vector(raw, ann):
    """One integer stage code per 30-s epoch of the recording (see STAGE_CODES).

    Epoch k covers samples [k*EPOCH_S*sfreq, (k+1)*EPOCH_S*sfreq). Epochs with no
    hypnogram label (before scoring starts or after it stops) and unscoreable labels stay -1.
    """
    n_epochs = int(raw.n_times // (EPOCH_S * raw.info["sfreq"]))   # drop a final partial epoch
    stages = np.full(n_epochs, -1, dtype=int)
    for onset, dur, desc in zip(ann.onset, ann.duration, ann.description):
        assert onset % EPOCH_S == 0 and dur % EPOCH_S == 0, f"label not on the 30-s grid: {desc} at {onset} s"
        first, last = int(onset // EPOCH_S), int((onset + dur) // EPOCH_S)
        stages[first:min(last, n_epochs)] = STAGE_CODES.get(desc, -1)
    return stages

# ======== Cleaning filter ========
def clean_filter(raw):
    """Return a band-passed copy (BROAD_BAND) of the EEG channels; EOG/EMG/Marker untouched."""
    return raw.copy().filter(l_freq=BROAD_BAND[0], h_freq=BROAD_BAND[1], picks="eeg",
                             **FILTER_KW, verbose="error")

def epochs_uv(raw, stages, code, ch=MAIN_CH):
    """All 30-s epochs of one stage from one channel, as an (n_epochs, 3000) array in µV."""
    n = int(EPOCH_S * raw.info["sfreq"])
    x = raw.get_data(picks=ch)[0, : len(stages) * n].reshape(len(stages), n) * 1e6   # V -> µV
    return x[stages == code]

def band_power(x, band, sfreq, n_fft):
    """Mean Welch power of the rows of x inside [band[0], band[1]] Hz (µV²/Hz)."""
    psd, f = psd_array_welch(x, sfreq, fmin=0, fmax=sfreq / 2, n_fft=n_fft, verbose="error")
    sel = (f >= band[0]) & (f <= band[1])
    return psd[:, sel].mean()


# ======== Automatic artifact rejection ========
def auto_reject(filt, stages, ch=MAIN_CH):
    "Per 30-s epoch of the cleaned signal: (too_big, too_flat, too_fast, hf_z)."
    sf = filt.info["sfreq"]
    n = int(EPOCH_S * sf)
    x = filt.get_data(picks=ch)[0, : len(stages) * n].reshape(len(stages), n) * 1e6   # µV
    too_big = np.ptp(x, axis=1) > P2P_MAX_UV
    too_flat = x.std(axis=1) < FLAT_SD_UV
    # 20-35 Hz power per epoch (Welch, 4-s segments), log10, robust z within this night's N2/N3
    psd, _ = psd_array_welch(x, sf, fmin=HF_BAND[0], fmax=HF_BAND[1], n_fft=int(4 * sf), verbose="error")
    hf = np.log10(psd.mean(axis=1))
    ref = hf[np.isin(stages, NREM)]
    med = np.median(ref)
    mad = 1.4826 * np.median(np.abs(ref - med))   # 1.4826 makes the MAD equal the SD for normal data
    hf_z = (hf - med) / mad
    return too_big, too_flat, hf_z > HF_Z_MAX, hf_z

# ======== Spindle-band signal, RMS envelope, counted samples ========
def sigma_rms(filt, band=SPINDLE_BAND, ch=MAIN_CH):
    "Return (sigma, rms) in µV, one value per sample: the band-passed channel and its RMS envelope."
    sf = filt.info["sfreq"]
    x = filt.get_data(picks=ch)[0] * 1e6                                    # cleaned signal, µV
    sigma = mne.filter.filter_data(x, sf, band[0], band[1],
                                   l_trans_bandwidth=SPINDLE_TRANS_HZ, h_trans_bandwidth=SPINDLE_TRANS_HZ,
                                   **FILTER_KW, verbose="error")
    w = int(round(RMS_WINDOW_S * sf))                                       # 0.1 s = 10 samples
    rms = np.sqrt(np.convolve(sigma ** 2, np.ones(w) / w, mode="same"))     # square -> mean -> root
    return sigma, rms


# Margin = half the length of the spindle filter MNE builds from these settings.
SPINDLE_FIR = mne.filter.create_filter(None, SFREQ, SPINDLE_BAND[0], SPINDLE_BAND[1],
                              l_trans_bandwidth=SPINDLE_TRANS_HZ, h_trans_bandwidth=SPINDLE_TRANS_HZ,
                              fir_window=FILTER_KW["fir_window"], fir_design=FILTER_KW["fir_design"],
                              phase=FILTER_KW["phase"], verbose="error")
MARGIN_S = len(SPINDLE_FIR) / SFREQ / 2


def counted_samples(stage_final, n_times, sf):
    "True for samples inside kept N2/N3 epochs and more than MARGIN_S away from any excluded epoch."
    n = int(EPOCH_S * sf)
    good = np.zeros(n_times, bool)
    good[: len(stage_final) * n] = np.repeat(np.isin(stage_final, NREM), n)
    m = int(np.ceil(MARGIN_S * sf))
    near_bad = np.convolve(~good, np.ones(2 * m + 1), mode="same") > 0      # widen every excluded stretch by m
    return good & ~near_bad

# ======== Spindle detector ========
def runs(mask):
    "Start and end (exclusive) sample indices of each unbroken run of True."
    d = np.diff(np.r_[0, mask.astype(np.int8), 0])
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)

def detect_spindles(sigma, rms, ok, thr, sf, dur_range=None, edge=None, report=None):
    """One dict per spindle, from the RMS curve within counted samples.
    edge=None : one threshold (workshop version): a spindle is a run of rms > thr.
    edge=value: two thresholds (section 9c): a candidate is a run of rms > edge that reaches thr;
                its start and end are where rms falls below edge (Nir et al. 2011).
    Then: merge gaps < MERGE_GAP_S, keep durations within dur_range.
    report: optional dict; counts candidates dropped as 'too short' / 'too long'."""
    dur_range = dur_range or SPINDLE_DUR_S                # section 13 passes other values
    if edge is None:
        st_, en_ = runs((rms > thr) & ok)
    else:
        st_, en_ = runs((rms > edge) & ok)
        keep = np.array([rms[a:b].max() > thr for a, b in zip(st_, en_)], bool)
        st_, en_ = st_[keep], en_[keep]
    if len(st_) == 0:
        return []
    merged = [[st_[0], en_[0]]]
    for s, e in zip(st_[1:], en_[1:]):
        if (s - merged[-1][1]) / sf < MERGE_GAP_S:      # gap shorter than MERGE_GAP_S -> same spindle
            merged[-1][1] = e
        else:
            merged.append([s, e])
    out = []
    for s, e in merged:
        dur = (e - s) / sf
        if not (dur_range[0] <= dur <= dur_range[1]):
            if report is not None:
                k = "too short" if dur < dur_range[0] else "too long"
                report[k] = report.get(k, 0) + 1
            continue
        seg = sigma[s:e]
        pk = s + int(np.argmax(rms[s:e]))
        out.append({"start_s": s / sf, "end_s": e / sf, "peak_s": pk / sf, "duration_s": dur,
                    "peak_rms_uv": rms[pk], "p2p_uv": np.ptp(seg),
                    "freq_hz": np.sum(np.diff(np.signbit(seg)) != 0) / 2 / dur})
    return out

SP_COLS = ["start_s", "end_s", "peak_s", "duration_s", "peak_rms_uv", "p2p_uv", "freq_hz"]

# ======== Helpers ========
def overlaps(a, b):
    "For each spindle in a: does it overlap any spindle of b in the same night?"
    out = np.zeros(len(a), bool)
    for nid, g in a.groupby("night_id"):
        h = b[b.night_id == nid]
        if len(h):
            out[np.flatnonzero(a.night_id.to_numpy() == nid)] = (
                (g.start_s.to_numpy()[:, None] < h.end_s.to_numpy()[None]) &
                (g.end_s.to_numpy()[:, None] > h.start_s.to_numpy()[None])).any(axis=1)
    return out

def rank_biserial(diff):
    d = diff[diff != 0]
    r = pd.Series(np.abs(d)).rank().to_numpy()
    return (r[d > 0].sum() - r[d < 0].sum()) / r.sum()


# ======== Figure: one panel per spindle ========
def plot_spindles(picks, title, fname, ncols=4, half_s=2.0, other=None, label_col=None):
    """One panel per spindle: cleaned EEG, 11-16 Hz signal and raw EMG around the RMS peak.
    other: optional second detection table; its start/end in the window are drawn as red dashed lines."""
    picks = picks.sort_values(["night_id", "peak_s"])
    nrows = int(np.ceil(len(picks) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.2 * ncols, 2.6 * nrows), squeeze=False)
    cache = {}
    for ax, (_, r) in zip(axes.flat, picks.iterrows()):
        if r.night_id not in cache:                      # load each night once
            raw, _ = load_night(r.night_id)
            filt = clean_filter(raw)
            sig, _ = sigma_rms(filt)
            cache[r.night_id] = (filt.get_data(picks=MAIN_CH)[0] * 1e6, sig,
                                 raw.get_data(picks="EMG submental")[0] * 1e6)
            del raw, filt
        x, sig, emg = cache[r.night_id]
        c = int(r.peak_s * SFREQ); h = int(half_s * SFREQ)
        t = np.arange(-h, h) / SFREQ
        e = emg[c - h:c + h] - np.median(emg[c - h:c + h])
        ax.plot(t, x[c - h:c + h], "k", lw=0.6)
        ax.plot(t, sig[c - h:c + h] - 120, "tab:green", lw=0.6)
        ax.plot(t, np.clip(e * 3, -40, 40) - 200, "tab:orange", lw=0.5)
        ax.axvspan(r.start_s - r.peak_s, r.end_s - r.peak_s, color="tab:blue", alpha=0.15)
        if other is not None:
            o = other[(other.night_id == r.night_id) & (other.end_s > r.peak_s - half_s) & (other.start_s < r.peak_s + half_s)]
            for q in o.itertuples():
                for edge_t in (q.start_s, q.end_s):
                    ax.axvline(edge_t - r.peak_s, color="tab:red", ls="--", lw=0.9)
        ax.set(ylim=(-250, 110), yticks=[], xlim=(-half_s, half_s))
        parts = [f"{r.night_id} {r.peak_s / 60:.1f} min"]
        if pd.notna(r.get("stage", np.nan)): parts.append(f"N{int(r['stage'])}")
        info = [f"{r['duration_s']:.2f} s" if pd.notna(r.get("duration_s", np.nan)) else None,
                f"{r['freq_hz']:.1f} Hz" if pd.notna(r.get("freq_hz", np.nan)) else None,
                f"{r['p2p_uv']:.0f} µV" if pd.notna(r.get("p2p_uv", np.nan)) else None]
        head = " ".join(parts) + (" | " + ", ".join(x for x in info if x) if any(info) else "")
        ax.set_title(head + (f"\n{r[label_col]}" if label_col else ""), fontsize=8)
    for ax in axes.flat[len(picks):]:
        ax.axis("off")
    axes[0][0].plot([-1.9, -1.9], [0, 100], "k", lw=2); axes[0][0].text(-1.85, 40, "100 µV", fontsize=7)
    fig.suptitle(title + "   (black: cleaned EEG; green: 11-16 Hz; orange: raw EMG x3; shaded: detection)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(RESULTS / fname, dpi=130)
    plt.show()
    return picks


# ======== SO-spindle coupling, main analysis (notebook 04, section 15) ========
SO_BAND = (0.16, 1.25)          # Helfrich et al. 2018: SO band-pass
SO_DUR_S = (0.8, 2.0)           # Helfrich et al. 2018: full SO cycle between consecutive +/- zero crossings
SO_AMP_PCT = 75                 # Helfrich et al. 2018: keep SOs above the 75th percentile of amplitude (here per subject, both nights)
COUPLING_N_DRAWS = 1000         # ours: draws to equalise spindle counts between nights before computing MVL
