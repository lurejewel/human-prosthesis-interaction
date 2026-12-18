"""Compare the identified LASSO controller with the SCONE teacher UN.par.

Reads:
    experiments/SQR_walking/lasso/identify_lasso_controller.log   (our gains/biases)
    tests/teacher_recovery_UN/UN.par                              (SCONE teacher)

Prints the full parameter lists and the three-way comparison of
(source muscle, signal type, target muscle) connections per gait phase.
"""

import re
import sys
from collections import defaultdict

ROOT = __import__("os").path.abspath(__import__("os").path.join(
    __import__("os").path.dirname(__file__), "..", ".."))
LOG = __import__("os").path.join(
    ROOT, "experiments", "SQR_walking", "lasso", "identify_lasso_controller.log")
PAR = __import__("os").path.join(ROOT, "tests", "teacher_recovery_UN", "UN.par")

# ---------------------------------------------------------------- our side
PHASE_RE = re.compile(r"^\[(stance|swing) \| gait phase")
BIAS_RE = re.compile(r"^\s+(\w+) \(bias = ([-+0-9.eE]+)\):")
GAIN_RE = re.compile(r"^\s+(\w+)\.(\w+)\s+->\s+(\w+)\s*:\s*gain = ([-+0-9.eE]+)")

ours = []          # (phase, src, sig, tgt, gain)
biases = []        # (phase, muscle, bias)
phase = None
with open(LOG, encoding="utf-8", errors="replace") as fh:
    for line in fh:
        m = PHASE_RE.match(line)
        if m:
            phase = m.group(1)
            continue
        m = BIAS_RE.match(line)
        if m and phase:
            biases.append((phase, m.group(1), float(m.group(2))))
            continue
        m = GAIN_RE.match(line)
        if m and phase:
            src, feat, tgt, gain = m.groups()
            sig = "length" if feat == "fiber_length_norm" else "force"
            ours.append((phase, src.removesuffix("_r"), sig,
                         tgt.removesuffix("_r"), float(gain)))

# ---------------------------------------------------------------- UN.par
# S<code>.<src>[-<tgt>].<type>; code 11111 = all phases, 00011 = stance
# (EarlyStance LateStance), 11100 = swing (Liftoff Swing Landing)
CODE_PHASE = {"11111": ("stance", "swing"), "00011": ("stance",),
              "11100": ("swing",)}
TYPE_SIG = {"KL": "length", "KF": "force", "L0": "offset",
            "KP": "pelvis_pos", "KV": "pelvis_vel"}

un = []            # (phase, src, sig, tgt, value, name)
un_other = []      # parameters with no counterpart in our linear model
with open(PAR, encoding="utf-8", errors="replace") as fh:
    for line in fh:
        parts = line.split()
        if not parts:
            continue
        name = parts[0]
        val = float(parts[1])
        if not name.startswith("S"):
            un_other.append((name, val))
            continue
        code, rest, typ = name[1:].split(".")[0], name.split(".")[1], name.split(".")[2]
        if "-" in rest:
            src, tgt = rest.split("-", 1)
        else:
            src = tgt = rest
        sig = TYPE_SIG[typ]
        for ph in CODE_PHASE[code]:
            if sig in ("length", "force"):
                un.append((ph, src, sig, tgt, val, name))
            else:
                un_other.append((name, val))

# ---------------------------------------------------------------- compare
def key(t):
    return (t[1], t[2], t[3])          # (src, sig, tgt)

our_set = {(p, key(t)) for t in ours for p in [t[0]]}
un_set = {(p, key(t)) for t in un for p in [t[0]]}

both = sorted(our_set & un_set)
ours_only = sorted(our_set - un_set)
un_only = sorted(un_set - our_set)

print(f"our parameters : {len(ours)} gains + {len(biases)} biases "
      f"= {len(ours) + len(biases)}")
un_names = {x[5] for x in un}
print(f"UN.par         : {len(un_names)} length/force parameters + "
      f"{len({n for n, _ in un_other})} other = "
      f"{len(un_names) + len({n for n, _ in un_other})} unique names "
      f"(S11111 entries are counted once here, twice in the slot comparison)")
print(f"connection slots compared (phase, src, signal, target): "
      f"{len(our_set)} ours / {len(un_set)} UN.par")
print(f"  both      : {len(both)}")
print(f"  ours only : {len(ours_only)}")
print(f"  UN only   : {len(un_only)}")

self_ours = sum(1 for t in ours if t[1] == t[3])
self_un = sum(1 for t in un if t[1] == t[3])
print(f"self-feedback gains: ours {self_ours}/{len(ours)}, "
      f"UN.par {self_un}/{len(un)}")

print("\n=== 1. BOTH (present in ours and in UN.par) ===")
for ph, (s, g, t) in both:
    og = [x[4] for x in ours if x[0] == ph and key(x) == (s, g, t)]
    ug = [x[4] for x in un if x[0] == ph and key(x) == (s, g, t)]
    print(f"  [{ph:6s}] {s:<12s} {g:<7s} -> {t:<12s} "
          f"ours {og[0]:+.4f}   UN {ug[0]:+.4f}")

print("\n=== 2. OURS ONLY (not in UN.par) ===")
for ph, (s, g, t) in ours_only:
    og = [x[4] for x in ours if x[0] == ph and key(x) == (s, g, t)]
    print(f"  [{ph:6s}] {s:<12s} {g:<7s} -> {t:<12s}  gain {og[0]:+.4f}")

print("\n=== 3. UN.par ONLY (not identified by us) ===")
for ph, (s, g, t) in un_only:
    ug = [x[4] for x in un if x[0] == ph and key(x) == (s, g, t)]
    nm = [x[5] for x in un if x[0] == ph and key(x) == (s, g, t)]
    print(f"  [{ph:6s}] {s:<12s} {g:<7s} -> {t:<12s}  gain {ug[0]:+.4f}   ({nm[0]})")

print("\n=== UN.par parameters with no counterpart in our linear model ===")
for name, val in un_other:
    print(f"  {name:<40s} {val:+.4f}")

print("\n=== our biases (our model has an additive bias, UN.par has L0 offsets) ===")
for ph, m, b in biases:
    print(f"  [{ph:6s}] {m:<14s} bias {b:+.4f}")
