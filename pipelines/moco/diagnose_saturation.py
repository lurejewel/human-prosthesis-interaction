"""Diagnose why MocoInverse saturates a muscle's excitation.

For one trial it reports, at the instants where a muscle's excitation is
pinned at 1:
  * the muscle's normalised fiber length, force-length and force-velocity
    multipliers and normalised fiber velocity (under exactly the ModOps that
    pipelines/moco/moco_inverse.py applies),
  * the joint-moment demand from independent inverse dynamics,
  * what the muscles and the reserve actuator actually supply, and
  * the capacity the model could have supplied at that instant.

Usage:
    python diagnose_saturation.py --trial experiments/SQR_walking \
        --solution moco_outputs/B30_cont2_final.sto \
        --ik moco_outputs/ik_radians.mot \
        --id ResultsInverseDynamics/level_walking_id_15Hz.sto \
        --grf level_walking_grf.mot --muscle soleus_r
"""

import argparse
import os
import sys

import numpy as np
import opensim as osim

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_cycle_excitation import read_sto, read_grf_column, heel_strikes  # noqa: E402

KNEE = {"rect_fem_r", "vasti_r", "hamstrings_r", "bifemsh_r"}
ANKLE = {"soleus_r", "gastroc_r", "tib_ant_r"}


def joint_of(name):
    if name in ANKLE:
        return "ankle_dorsiflexion_r"
    if name in KNEE:
        return "knee_extension_r"
    return "hip_flexion_r"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trial", required=True)
    ap.add_argument("--solution", required=True)
    ap.add_argument("--ik", required=True)
    ap.add_argument("--id", required=True)
    ap.add_argument("--grf", required=True)
    ap.add_argument("--muscle", default="soleus_r")
    ap.add_argument("--sat", type=float, default=0.99)
    ap.add_argument("--step", type=int, default=1, help="sample every N-th point")
    args = ap.parse_args(argv)

    sol_path = os.path.join(args.trial, args.solution)
    t, labels, data = read_sto(sol_path)
    if args.step > 1:
        t, data = t[::args.step], data[::args.step]
    labels = list(labels)
    col = {lab: j for j, lab in enumerate(labels)}
    act = {lab.rsplit("/", 1)[0].rsplit("/", 1)[-1]: j
           for j, lab in enumerate(labels) if lab.endswith("/activation")}
    exc = {lab.rsplit("/", 1)[-1]: j for j, lab in enumerate(labels)
           if lab.startswith("/forceset/") and not lab.endswith("/activation")
           and not lab.rsplit("/", 1)[-1].startswith(("residual_", "reserve_"))}
    ctrl = {lab.rsplit("/", 1)[-1]: j for j, lab in enumerate(labels)
            if lab.startswith("/forceset/") and
            lab.rsplit("/", 1)[-1].startswith(("residual_", "reserve_"))}

    t_ik, ik_labels, ik = read_sto(os.path.join(args.trial, args.ik))
    id_path = os.path.join(args.trial, args.id)
    if os.path.isfile(id_path):
        t_id, id_labels, idd = read_sto(id_path)
        idc = {lab: j for j, lab in enumerate(id_labels)}
    else:
        t_id, idd, idc = None, None, {}
    t_grf, vy = read_grf_column(os.path.join(args.trial, args.grf),
                                "ground_force2_vy", t[0] - 5, t[-1] + 5)
    strikes, _ = heel_strikes(t_grf, vy)
    strikes = strikes[(strikes >= t[0]) & (strikes <= t[-1])]

    def phase_of(tt):
        k = np.searchsorted(strikes, tt, side="right") - 1
        if k < 0 or k >= len(strikes) - 1:
            return np.nan
        return (tt - strikes[k]) / (strikes[k + 1] - strikes[k])

    mp = osim.ModelProcessor(os.path.join(args.trial, os.path.basename(
        [f for f in os.listdir(args.trial) if f.endswith("_simbody.osim")][0])))
    mp.append(osim.ModOpIgnoreTendonCompliance())
    mp.append(osim.ModOpReplaceMusclesWithDeGrooteFregly2016())
    mp.append(osim.ModOpIgnorePassiveFiberForcesDGF())
    mp.append(osim.ModOpScaleActiveFiberForceCurveWidthDGF(1.5))
    m = mp.process()
    s = m.initSystem()
    cs, mus = m.getCoordinateSet(), m.getMuscles()
    cnames = [cs.get(i).getName() for i in range(cs.getSize())]
    ik_col = [ik_labels.index(n) for n in cnames]
    dt_ik = float(np.median(np.diff(t_ik)))

    target = args.muscle
    n = len(t)
    rec = dict(lcen=np.zeros(n), fl=np.zeros(n), fv=np.zeros(n),
               vnorm=np.zeros(n), arm=np.zeros(n), force=np.zeros(n),
               cap=np.zeros(n))
    joints = {"ankle_dorsiflexion_r": np.zeros(n), "knee_extension_r": np.zeros(n),
              "hip_flexion_r": np.zeros(n)}
    cap_joint = {k: np.zeros(n) for k in joints}
    contrib = {}
    for k in range(n):
        tk = t[k]
        i0 = int(np.argmin(np.abs(t_ik - tk)))
        i1 = min(i0 + 1, len(t_ik) - 1)
        for i, nm in enumerate(cnames):
            c = cs.get(i)
            v0, v1 = ik[i0, ik_col[i]], ik[i1, ik_col[i]]
            c.setValue(s, float(v0), False)
            c.setSpeedValue(s, float((v1 - v0) / dt_ik))
        for nm, j in act.items():
            mus.get(nm).setActivation(s, float(data[k, j]))
        m.realizeDynamics(s)
        for i in range(mus.getSize()):
            mu = mus.get(i)
            nm = mu.getName()
            if not nm.endswith("_r"):
                continue
            f = float(mu.getTendonForce(s))
            fl, fv = (mu.getActiveForceLengthMultiplier(s),
                      mu.getForceVelocityMultiplier(s))
            for j in joints:                      # biarticular muscles count twice
                arm = mu.getGeometryPath().computeMomentArm(s, cs.get(j))
                if arm == 0.0:
                    continue
                joints[j][k] += arm * f
                cap_joint[j][k] += (abs(arm) * mu.getMaxIsometricForce() * fl * fv)
                contrib.setdefault((nm, j), np.zeros(n))[k] = arm * f
            if nm == target:
                j = joint_of(nm)
                rec["lcen"][k] = mu.getFiberLength(s) / mu.getOptimalFiberLength()
                rec["fl"][k] = fl
                rec["fv"][k] = fv
                rec["vnorm"][k] = mu.getFiberVelocity(s) / mu.getOptimalFiberLength()
                rec["arm"][k] = mu.getGeometryPath().computeMomentArm(s, cs.get(j))
                rec["force"][k] = f
                rec["cap"][k] = abs(rec["arm"][k]) * mu.getMaxIsometricForce() * fl * fv

    def id_at(name):
        if idc and name in idc:
            return np.interp(t, t_id, idd[:, idc[name]])
        return None

    res_ankle = data[:, ctrl["reserve_jointset_ankle_r_ankle_dorsiflexion_r"]]
    res_knee = data[:, ctrl["reserve_jointset_knee_r_knee_extension_r"]]
    mus_ankle, mus_knee = joints["ankle_dorsiflexion_r"], joints["knee_extension_r"]
    dem_ankle_id, dem_knee_id = id_at("ankle_dorsiflexion_r_moment"), id_at("knee_extension_r_moment")
    dem_ankle = dem_ankle_id if dem_ankle_id is not None else mus_ankle + res_ankle
    dem_knee = dem_knee_id if dem_knee_id is not None else mus_knee + res_knee
    src = "ID file" if dem_ankle_id is not None else "implied (muscles + reserve)"

    sat = data[:, exc[target]] >= args.sat
    print(f"trial      : {args.trial}")
    print(f"solution   : {args.solution}  ({t[0]:.3f}-{t[-1]:.3f} s, {n} samples)")
    print(f"{target} excitation >= {args.sat}: {sat.mean()*100:.1f}% of the time "
          f"({sat.sum()} samples)")
    ph = np.array([phase_of(x) for x in t[sat]])
    if np.isfinite(ph).any():
        print(f"  phase of the saturated samples: median {np.nanmedian(ph)*100:.0f}% "
              f"(IQR {np.nanpercentile(ph,25)*100:.0f}-{np.nanpercentile(ph,75)*100:.0f}%), "
              f"cycles with saturation: "
              f"{len(np.unique(np.searchsorted(strikes, t[sat]) - 1))}/{len(strikes)-1}")

    if not sat.any():
        print(f"\n{target} is never saturated in this solution; "
              f"skipping the saturated-instant sections.")
    else:
        print(f"\n{target} at the saturated instants (mean +- sd over them):")
        for key, lab in [("lcen", "normalised fiber length"),
                         ("fl", "force-length multiplier"),
                         ("fv", "force-velocity multiplier"),
                         ("vnorm", "fiber velocity / lopt [1/s]"),
                         ("arm", "moment arm [m]"),
                         ("force", "tendon force [N]"),
                         ("cap", "max moment available [N*m]")]:
            v = rec[key][sat]
            print(f"  {lab:<28} {v.mean():>10.3f} +- {v.std():>7.3f}   "
                  f"min {v.min():>9.3f}  max {v.max():>9.3f}")
    print(f"\n  over the WHOLE window:")
    for key, lab in [("fv", "force-velocity multiplier"),
                     ("fl", "force-length multiplier")]:
        v = rec[key]
        print(f"  {lab:<28} mean {v.mean():>8.3f}  min {v.min():>8.3f}  "
              f"share < 0.5: {(v < 0.5).mean()*100:>5.1f}%  "
              f"share < 0.8: {(v < 0.8).mean()*100:>5.1f}%")
    v = rec["vnorm"]
    print(f"  {'fiber velocity / lopt [1/s]':<28} mean {v.mean():>8.3f}  "
          f"min {v.min():>8.3f}  share < -2: {(v < -2).mean()*100:>5.1f}%")

    for jname, mus, res, dem, cap in [
            ("ankle", mus_ankle, res_ankle, dem_ankle, cap_joint["ankle_dorsiflexion_r"]),
            ("knee", mus_knee, res_knee, dem_knee, cap_joint["knee_extension_r"])]:
        print(f"\n{jname} moment balance [N*m] (whole window, demand from {src}):")
        print(f"  demand         peak |.| {np.abs(dem).max():8.1f}")
        print(f"  muscles supply peak |.| {np.abs(mus).max():8.1f}")
        print(f"  reserve supply peak |.| {np.abs(res).max():8.1f}   "
              f"reserve share of |demand|: {np.abs(res).sum()/np.abs(dem).sum()*100:.1f}%")
        print(f"  capacity (all right {jname} muscles, full activation) peak {cap.max():.1f}")
        if dem_ankle_id is not None:
            bal = mus + res - dem
            print(f"  balance error  rms {np.sqrt(np.mean(bal**2)):8.2f}  "
                  f"max |.| {np.abs(bal).max():.1f}")

    if sat.any():
        print(f"\nat the {target}-saturated instants, per-muscle contribution [N*m]:")
        tj = joint_of(target)
        for nm, jj in sorted(contrib):
            if jj != tj:
                continue
            c = contrib[(nm, jj)][sat]
            e = data[sat, exc[nm]]
            print(f"  {nm:<14} moment {c.mean():>8.1f} +- {c.std():>6.1f}   "
                  f"excitation {e.mean():.3f} (max {e.max():.3f})")
        print(f"  {'reserve':<14} moment {res_ankle[sat].mean():>8.1f} +- "
              f"{res_ankle[sat].std():>6.1f}")
        print(f"  {'demand':<14} moment {dem_ankle[sat].mean():>8.1f} +- "
              f"{dem_ankle[sat].std():>6.1f}   ({src})")
        print(f"  {target} capacity {rec['cap'][sat].mean():.1f} "
              f"(min {rec['cap'][sat].min():.1f})")

    print(f"\nknee muscles (whole window):")
    for nm in sorted(KNEE):
        j = exc[nm]
        print(f"    {nm:<14} excitation mean {data[:, j].mean():.3f}  "
              f"max {data[:, j].max():.3f}  share>=0.99 {(data[:, j] >= 0.99).mean()*100:5.1f}%")

    big = np.abs(res_knee) >= np.percentile(np.abs(res_knee), 95)
    print(f"\nat the instants where the knee reserve is largest (top 5%, "
          f"{big.sum()} samples):")
    print(f"  {'demand':<14} moment {dem_knee[big].mean():>8.1f} +- {dem_knee[big].std():>6.1f}")
    print(f"  {'reserve':<14} moment {res_knee[big].mean():>8.1f} +- {res_knee[big].std():>6.1f}")
    print(f"  {'capacity':<14} moment {cap_joint['knee_extension_r'][big].mean():>8.1f} "
          f"(min {cap_joint['knee_extension_r'][big].min():.1f})")
    for nm, jj in sorted(contrib):
        if jj != "knee_extension_r":
            continue
        c = contrib[(nm, jj)][big]
        e = data[big, exc[nm]]
        print(f"  {nm:<14} moment {c.mean():>8.1f} +- {c.std():>6.1f}   "
              f"excitation {e.mean():.3f} (max {e.max():.3f})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
