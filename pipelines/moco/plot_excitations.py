"""Plot muscle excitation from MocoInverse solutions.

Usage:
    python plot_excitations.py <solution-or-excitation.sto> [--out DIR] [--zoom T0 T1]
                               [--semg REF.sto] [--seams T0 T1 SEG]
"""

import argparse
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_sto(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    ih = next(i for i, l in enumerate(lines)
              if l.strip().lower().startswith("endheader"))
    labels = lines[ih + 1].strip().split("\t")[1:]   # drop the time column
    data = np.loadtxt(lines[ih + 2:])
    return data[:, 0], labels, data[:, 1:]


def muscle_columns(labels):
    """Indices and names of muscle excitation (control) columns.

    Only `/forceset/<name>` counts: state columns (`/activation`,
    `/normalized_tendon_force`) and derivative columns have a second path
    segment and are skipped.
    """
    idx, names = [], []
    for j, lab in enumerate(labels):
        if not lab.startswith("/forceset/"):
            continue
        rest = lab[len("/forceset/"):]
        if "/" in rest:
            continue
        if rest.startswith(("residual_", "reserve_")):
            continue
        idx.append(j)
        names.append(rest)
    return idx, names


def grid_figure(t, x, names, title, xlim=None, seams=None, ref=None):
    n = len(names)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(17, 2.1 * nrow),
                             sharex=True, sharey=True)
    axes = np.atleast_2d(axes)
    for k in range(nrow * ncol):
        ax = axes[k // ncol][k % ncol]
        if k >= n:
            ax.axis("off")
            continue
        ax.plot(t, x[:, k], lw=0.5, color="#1f4e79")
        if ref is not None:
            ax.plot(ref[0], ref[1][:, k], lw=0.9, color="#c0392b", alpha=0.85)
        if seams is not None:
            for s in seams:
                ax.axvline(s, color="0.75", lw=0.6, ls="--")
        ax.set_ylim(-0.02, 1.05)
        ax.grid(alpha=0.25, lw=0.4)
        ax.set_ylabel(names[k], fontsize=8)
        ax.tick_params(labelsize=7)
        if xlim:
            ax.set_xlim(*xlim)
    axes[-1][0].set_xlabel("time (s)")
    fig.suptitle(title, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    return fig


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("solution")
    ap.add_argument("--out", default=None)
    ap.add_argument("--zoom", nargs=2, type=float, default=None)
    ap.add_argument("--semg", default=None)
    ap.add_argument("--seams", nargs=3, type=float, default=None,
                    metavar=("T0", "T1", "SEG"))
    ap.add_argument("--tracked", nargs="*", default=None,
                    help="muscle names to overlay with the sEMG reference")
    ap.add_argument("--side", choices=["right", "left", "both"], default="right")
    args = ap.parse_args(argv)

    out = args.out or os.path.join(os.path.dirname(os.path.abspath(args.solution)),
                                   "figures_excitation")
    os.makedirs(out, exist_ok=True)

    t, labels, data = read_sto(args.solution)
    idx, names = muscle_columns(labels)
    if args.side != "both":
        suffix = "_r" if args.side == "right" else "_l"
        keep = [k for k, n in enumerate(names) if n.endswith(suffix)]
        idx = [idx[k] for k in keep]
        names = [names[k] for k in keep]
    x = data[:, idx]
    stem = os.path.splitext(os.path.basename(args.solution))[0]

    seams = None
    if args.seams:
        t0, t1, seg = args.seams
        seams = [t0 + k * seg for k in range(1, int((t1 - t0) / seg) + 1)
                 if t0 + k * seg < t1 - 1e-9]

    fig = grid_figure(t, x, names, f"{stem}: muscle excitation, {args.side} leg "
                      f"({len(names)} muscles, {t[0]:.3f}-{t[-1]:.3f} s, "
                      f"dt={np.median(np.diff(t))*1000:.1f} ms)",
                      seams=seams)
    p1 = os.path.join(out, "01_excitation_full.png")
    fig.savefig(p1, dpi=110)
    plt.close(fig)

    paths = [p1]
    if args.zoom:
        z0, z1 = args.zoom
        m = (t >= z0) & (t <= z1)
        fig = grid_figure(t[m], x[m], names,
                          f"{stem}: muscle excitation, {args.side} leg, "
                          f"zoom {z0:.3f}-{z1:.3f} s",
                          xlim=(z0, z1), seams=seams)
        p2 = os.path.join(out, "02_excitation_zoom.png")
        fig.savefig(p2, dpi=110)
        plt.close(fig)
        paths.append(p2)

    if args.semg and args.tracked:
        rt, rlabels, rdata = read_sto(args.semg)
        ridx = {lab.rsplit("/", 1)[-1]: j for j, lab in enumerate(rlabels)
                if lab.startswith("/forceset/")}
        sel = [i for i, n in enumerate(names) if n in args.tracked and n in ridx]
        ref = np.column_stack([np.interp(t, rt, rdata[:, ridx[names[i]]])
                               for i in sel])
        fig = grid_figure(t, x[:, sel], [names[i] for i in sel],
                          f"{stem}: excitation (blue) vs sEMG reference (red)",
                          seams=seams, ref=(t, ref))
        p3 = os.path.join(out, "03_excitation_vs_semg.png")
        fig.savefig(p3, dpi=110)
        plt.close(fig)
        paths.append(p3)

    for p in paths:
        print("wrote", p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
