"""Cycle-normalised muscle excitation (MocoInverse) vs sEMG, right leg.

Gait cycles are cut at right heel strike, detected from the vertical GRF with
the same contact rule as pipelines/preprocess/detect_steady_state.py
(vy > 20 N, stance >= 0.10 s, swing gap >= 0.04 s).  Every complete cycle that
lies inside the excitation time span is resampled to --n-points and averaged.

No further normalisation is applied by default: the sEMG reference is already
max-normalised over the recording's steady window, and the excitation control
lives in [0, 1] where 1 is the muscle's maximal excitation.

The reference is put in the same space as the excitation by applying the
scale factor the MocoInverse inner/outer loop actually used
(same convention as pipelines/moco/read_moco_results.m):

    B-form  (moco_inverse_s_used*_*.csv, column "s")     reference = sEMG / s
    A-form  (moco_inverse_gains*.csv,    column "gain")  reference = sEMG * g

Multi-segment scale files are averaged over segments, as in read_moco_results.m.

Usage (from a trial folder):
    python plot_cycle_excitation.py
    python plot_cycle_excitation.py --excitation moco_outputs/moco_inverse_excitations.sto \
        --grf walking1p0_grf.mot --semg walking1p0_emg_reference.sto
"""

import argparse
import csv
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RIGHT_MUSCLES = ["hamstrings_r", "bifemsh_r", "glut_max_r", "iliopsoas_r",
                 "rect_fem_r", "vasti_r", "gastroc_r", "soleus_r", "tib_ant_r"]

FORCE_THR = 20.0     # N, vertical force marking ground contact
MIN_STANCE = 0.10    # s, shorter contact runs are noise
MIN_GAP = 0.04       # s, shorter swing gaps are noise
DEFAULT_RIGHT_COL = "ground_force2_vy"   # belt 2 = right in SQR and JW


# --------------------------------------------------------------------------
# readers
# --------------------------------------------------------------------------
def read_sto(path):
    """-> (time, labels without the time column, data[nT, nCol])."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip().lower().startswith("endheader"):
                break
        else:
            raise SystemExit(f"{path}: no endheader")
        labels = fh.readline().split()
        data = np.loadtxt(fh)
    return data[:, 0], labels[1:], data[:, 1:]


def read_grf_column(path, col_name, t_lo, t_hi):
    """Stream a .mot and keep only (time, col_name) inside [t_lo, t_hi]."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip().lower().startswith("endheader"):
                break
        else:
            raise SystemExit(f"{path}: no endheader")
        labels = fh.readline().split()
        if col_name not in labels:
            raise SystemExit(f"{path}: column {col_name} not found (have {labels})")
        j = labels.index(col_name)
        t, v = [], []
        for line in fh:
            parts = line.split()
            if len(parts) <= j:
                continue
            tt = float(parts[0])
            if tt < t_lo or tt > t_hi:
                continue
            t.append(tt)
            v.append(float(parts[j]))
    return np.asarray(t), np.asarray(v)


def read_scale_file(path):
    """-> (kind, {muscle: value}, n_segments) for a B-form s or A-form gain file."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{path}: empty")
    cols = {c.lower(): c for c in rows[0]}
    if "muscle" not in cols:
        raise SystemExit(f"{path}: no 'muscle' column")
    if "s" in cols or "scale" in cols:
        kind, key = "B", cols.get("s") or cols["scale"]
    elif "gain" in cols:
        kind, key = "A", cols["gain"]
    else:
        raise SystemExit(f"{path}: no 's'/'scale'/'gain' column")
    values, segs = {}, set()
    for r in rows:
        segs.add(r[cols["segment"]]) if "segment" in cols else None
        values.setdefault(r[cols["muscle"]], []).append(float(r[key]))
    return kind, {m: float(np.mean(v)) for m, v in values.items()}, len(segs)


# --------------------------------------------------------------------------
# gait events
# --------------------------------------------------------------------------
def contact_runs(mask, fs):
    """Debounced (start, end) sample pairs of ground contact."""
    idx = np.flatnonzero(np.diff(np.concatenate(([0], mask.astype(int), [0]))))
    starts, ends = idx[0::2], idx[1::2]
    keep = (ends - starts) >= int(round(MIN_STANCE * fs))
    starts, ends = starts[keep], ends[keep]
    merged_s, merged_e = [], []
    for s, e in zip(starts, ends):
        if merged_s and (s - merged_e[-1]) < int(round(MIN_GAP * fs)):
            merged_e[-1] = e
        else:
            merged_s.append(s)
            merged_e.append(e)
    return list(zip(merged_s, merged_e))


def heel_strikes(t, vy):
    """-> (strike times, toe-off times) of the belt this vy belongs to."""
    fs = float(1.0 / np.median(np.diff(t)))
    runs = contact_runs(vy > FORCE_THR, fs)
    runs = [(s, e) for s, e in runs if s > 0 and e < len(t)]
    on = np.array([t[s] for s, e in runs])
    off = np.array([t[e] for s, e in runs])
    return on, off


def cycle_stack(t, y, strikes, n_points):
    """Resample every complete cycle onto a common phase grid."""
    phase = np.linspace(0.0, 1.0, n_points)
    return np.asarray([np.interp(a + phase * (b - a), t, y)
                       for a, b in zip(strikes[:-1], strikes[1:])])


def normalise(y, mode):
    if mode == "none":
        return y
    m = float(np.max(y))
    return y / m if m > 0 else y


# --------------------------------------------------------------------------
def find_one(folder, pattern):
    hits = sorted(glob.glob(os.path.join(folder, pattern)))
    return hits[0] if hits else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=None)
    ap.add_argument("--excitation", default=None,
                    help="MocoInverse excitations .sto (or a solution .sto)")
    ap.add_argument("--grf", default=None, help="GRF .mot (raw preferred)")
    ap.add_argument("--semg", default=None, help="sEMG reference .sto (unscaled)")
    ap.add_argument("--scale-file", default=None,
                    help="moco_inverse_s_used*_*.csv (B) or moco_inverse_gains*.csv (A)")
    ap.add_argument("--scale-kind", choices=["auto", "B", "A", "none"], default="auto")
    ap.add_argument("--right-col", default=DEFAULT_RIGHT_COL,
                    help="vertical GRF column of the right belt")
    ap.add_argument("--n-points", type=int, default=101)
    ap.add_argument("--norm", choices=["none", "max"], default="none",
                    help="extra normalisation; none (default) keeps both signals "
                         "on their own physically meaningful scales")
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)

    data_dir = args.data_dir or os.getcwd()
    exc_path = args.excitation or (find_one(os.path.join(data_dir, "moco_outputs"),
                                            "moco_inverse_excitations.sto")
                                   or find_one(data_dir, "*_excitations.sto"))
    if not exc_path:
        raise SystemExit("no excitation file; pass --excitation")
    exc_dir = os.path.dirname(os.path.abspath(exc_path))
    data_dir = args.data_dir or os.path.dirname(exc_dir) or os.getcwd()
    grf_path = args.grf or find_one(data_dir, "*_grf.mot")
    if not grf_path:
        raise SystemExit("no GRF file; pass --grf")
    semg_path = args.semg or find_one(data_dir, "*_emg_reference.sto")

    scale_path, kind, scale, n_seg = args.scale_file, None, {}, 1
    if args.scale_kind != "none":
        if not scale_path:
            scale_path = (find_one(exc_dir, "*_s_used*.csv")
                          or find_one(data_dir, "*_s_used*.csv")
                          or find_one(exc_dir, "*gains*.csv")
                          or find_one(data_dir, "*gains*.csv"))
        if scale_path:
            kind, scale, n_seg = read_scale_file(scale_path)
            if args.scale_kind in ("B", "A") and kind != args.scale_kind:
                raise SystemExit(f"{scale_path}: expected {args.scale_kind}-form file")

    t_exc, exc_labels, exc_data = read_sto(exc_path)
    exc_col = {lab.rsplit("/", 1)[-1]: j
               for j, lab in enumerate(exc_labels)
               if lab.startswith("/forceset/") and not lab.endswith("/activation")
               and not lab.rsplit("/", 1)[-1].startswith(("residual_", "reserve_"))}

    semg_col = {}
    if semg_path:
        t_semg, semg_labels, semg_data = read_sto(semg_path)
        semg_col = {lab.rsplit("/", 1)[-1]: j for j, lab in enumerate(semg_labels)
                    if lab.startswith("/forceset/")}

    t_lo, t_hi = float(t_exc[0]), float(t_exc[-1])
    t_grf, vy = read_grf_column(grf_path, args.right_col, t_lo - 5.0, t_hi + 5.0)
    strikes, toeoffs = heel_strikes(t_grf, vy)
    inside = strikes[(strikes >= t_lo) & (strikes <= t_hi)]
    if len(inside) < 3:
        raise SystemExit(f"only {len(inside)} right heel strikes inside "
                         f"[{t_lo:.3f}, {t_hi:.3f}] s; check --right-col / --grf")
    n_cycles = len(inside) - 1
    durations = np.diff(inside)
    toeoff_frac = [(c[0] - a) / (b - a)
                   for a, b in zip(inside[:-1], inside[1:])
                   for c in [toeoffs[(toeoffs > a) & (toeoffs < b)]] if len(c)]
    toeoff_mean = float(np.mean(toeoff_frac)) if toeoff_frac else float("nan")

    if kind == "B":
        ref_label = "sEMG / s" + (f" (mean over {n_seg} segments)" if n_seg > 1 else "")
    elif kind == "A":
        ref_label = "sEMG x gain" + (f" (mean over {n_seg} segments)" if n_seg > 1 else "")
    else:
        ref_label = "sEMG (unscaled)"

    print(f"excitation : {exc_path}")
    print(f"GRF        : {grf_path}  (right = {args.right_col})")
    print(f"sEMG       : {semg_path or '(none)'}")
    print(f"scale file : {scale_path or '(none)'}  -> reference = {ref_label}")
    print(f"window     : {t_lo:.3f} - {t_hi:.3f} s")
    print(f"cycles     : {n_cycles}  (duration {durations.mean():.4f} "
          f"+- {durations.std(ddof=1):.4f} s, toe-off at "
          f"{100 * toeoff_mean:.1f}% of the cycle)")
    print(f"normalise  : {args.norm}\n")

    phase = np.linspace(0.0, 1.0, args.n_points)
    x = 100.0 * phase
    fig, axes = plt.subplots(3, 3, figsize=(15, 10), sharex=True, sharey=True)
    rows, ymax = [], 0.0
    for k, name in enumerate(RIGHT_MUSCLES):
        ax = axes[k // 3][k % 3]
        entry = dict(muscle=name)
        if name not in exc_col:
            ax.set_title(f"{name}  (not in excitation file)", fontsize=9)
            continue
        y_exc = normalise(exc_data[:, exc_col[name]], args.norm)
        s_exc = cycle_stack(t_exc, y_exc, inside, args.n_points)
        m_exc, sd_exc = s_exc.mean(0), s_exc.std(0)
        ax.plot(x, m_exc, color="#1f4e79", lw=1.7, label="MocoInverse excitation")
        ax.fill_between(x, m_exc - sd_exc, m_exc + sd_exc, color="#1f4e79",
                        alpha=0.18, lw=0)
        ymax = max(ymax, float((m_exc + sd_exc).max()))

        if name in semg_col:
            y_emg = semg_data[:, semg_col[name]].astype(float)
            if kind == "B":
                y_emg = y_emg / scale.get(name, 1.0)
            elif kind == "A":
                y_emg = y_emg * scale.get(name, 1.0)
            y_emg = normalise(y_emg, args.norm)
            s_emg = cycle_stack(t_semg, y_emg, inside, args.n_points)
            m_emg, sd_emg = s_emg.mean(0), s_emg.std(0)
            ax.plot(x, m_emg, color="#c0392b", lw=1.7, label=ref_label)
            ax.fill_between(x, m_emg - sd_emg, m_emg + sd_emg, color="#c0392b",
                            alpha=0.18, lw=0)
            ymax = max(ymax, float((m_emg + sd_emg).max()))
            r = float(np.corrcoef(m_exc, m_emg)[0, 1])
            rng = float(m_emg.max() - m_emg.min())
            nrmse = float(np.sqrt(np.mean((m_exc - m_emg) ** 2)) / rng) if rng > 0 else float("nan")
            entry.update(r=r, nrmse=nrmse, scale=scale.get(name))
            title = f"{name}   r={r:.2f}  nRMSE={nrmse:.2f}"
            if name in scale:
                title += f"  s={scale[name]:.3f}" if kind == "B" else f"  g={scale[name]:.3f}"
            ax.set_title(title, fontsize=10)
        else:
            entry.update(r=None, nrmse=None, scale=None)
            ax.set_title(f"{name}   (no sEMG)", fontsize=10)
        if np.isfinite(toeoff_mean):
            ax.axvline(100 * toeoff_mean, color="0.6", ls="--", lw=0.8)
        ax.set_ylim(-0.02, 1.05 * ymax)
        ax.grid(alpha=0.25, lw=0.4)
        if k == 0:
            ax.legend(fontsize=8, loc="upper right")
        rows.append(entry)

    for ax in axes[-1]:
        ax.set_xlabel("gait cycle (%)")
    for ax in axes[:, 0]:
        ax.set_ylabel("amplitude")
    fig.suptitle(f"Right-leg muscle excitation vs {ref_label}, {n_cycles} cycles "
                 f"(heel-strike to heel-strike, mean +- 1 SD; dashed = mean toe-off)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.96))

    out = args.out or os.path.join(exc_dir, "figures_excitation",
                                   "cycle_excitation_vs_semg.png")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=130)
    plt.close(fig)

    print(f"{'muscle':<14}{'scale':>9}{'r(mean cycle)':>14}{'nRMSE':>10}")
    for e in rows:
        s = f"{e['scale']:.3f}" if e.get("scale") else "-"
        if e.get("r") is None:
            print(f"{e['muscle']:<14}{s:>9}{'-':>14}{'-':>10}")
        else:
            print(f"{e['muscle']:<14}{s:>9}{e['r']:>14.3f}{e['nrmse']:>10.3f}")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
