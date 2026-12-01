# Changelog — v3.0

*Changes from v2.0 to v3.0 of the Predictive Forward Simulation of Human Walking
framework (reflex-based musculoskeletal model optimised via CMA-ES).*

v3.0 turns the v2.0 prototype into a **multi-experiment, measured-data-informed
pipeline**: reflex controllers are identified from MocoInverse solutions of
real walking trials (Vicon/GRF/sEMG), every experiment group is a
self-contained trial folder with its own initial state, and the simulation
core runs on an upgraded 18-muscle model with bounded, anatomically-priorised
LASSO coefficients.

---

## Breaking changes

- **Entry point renamed**: `demo_predictiveForwardSimulation_humanModel.m` →
  **`main.m`**.  The experiment group is selected by a single `trialDir`
  variable; controller, checkpoint and optimisation results all resolve
  inside that trial folder.
- **Repository layout**: shared pipeline code now lives in
  `pipelines/{preprocess, moco, lasso}`; experiment data and products live in
  `experiments/<TRIAL>/` (e.g. `SQR_walking`, `JW_walking1p0`).  The
  `Sparse Group LASSO Validation/` directory and the central
  `experiments/moco/outputs/` store are gone; `results/` is a legacy archive.
- **Model upgrade**: `human0714` (16 DOF, 14 muscles) → **`human0918`
  (9 active DOF, 18 Hill-type muscles, 9 per leg)**.  In 2026-11 all
  `max_isometric_force` values were doubled to match the subject-specific
  `SQR_simbody` model.  **Old checkpoints and optimisation results cannot be
  resumed**; CMA-ES must be re-run.
- **Controller format**: per-phase 22×7 matrices (v2.0) → **grouped v2 format
  with 26 features × 9 muscles per side**, stance/swing phase groups sharing
  one `beta`/`bias`/`mask` (no parameter duplication).  v2.0-era 22×7
  controller files are not loadable — re-identify from data.
- **Legacy hand-crafted controller removed** (deprecated in v2.x): the
  28-parameter CNS-inspired backend and its `DEPRECATED_*` helpers are
  deleted.  The LASSO controller is the only backend.
- **Coordinate renames**: `knee_flexion_r/l` → `knee_extension_r/l`,
  `ankle_angle_r/l` → `ankle_dorsiflexion_r/l` (sign conventions unified).
- **UN.sto / SCONE identification path removed**: `Adaptive_LASSO_StanceSwing`
  and the SCONE legacy artifacts are deleted; `UN.sto` survives only as a
  test fixture (`tests/fixtures/UN.sto`).  The measured-data MocoInverse
  pipeline is the sole identification front end.
- **`prepare_fresh_start(projName, motionData)`**: the former internal
  `lassoFile` is now a required input; the initial-state file is resolved
  from the controller's `initStatePath` field, never hard-coded.

## Added

### Measured-data front end (v2.3 milestone)
- **Preprocessing pipeline** (`pipelines/preprocess/`): GRF/IK zero-phase
  filtering, sEMG despiking/rectification/envelope, steady-state window
  detection, EMG reference generation; `setup_group_pipeline.py` copies the
  masters into each trial folder so every group is self-contained.
- **MocoInverse with sEMG tracking** (`pipelines/moco/`): `moco_inverse.py`
  solves segment-wise MocoInverse on measured kinematics/GRF; A-form
  `(u − g·e)²` and reverse-scaled B-form `(e − s·u)²` tracking goals with
  per-muscle scale factors `s`, updated by a closed-form outer loop
  (`run_B30_continue.py`, `s_i = Σe_i·u_i / Σu_i²`, clipped 0.5–2).
- **MocoInverse → LASSO interface** (`build_lasso_dataset.m`): reconstructs
  `fiber_length_norm`/`mtu_force_norm` with the *predictive* model
  (sub-stepped fibre integration), rebuilds the exact 0..4 gait phases from
  0.02·BW GRF + pelvis/calcn COM, cleans raw excitation (Hampel despike +
  zero-phase low-pass), and emits `sampleWeight` for chunk seams/invalid
  samples.  Missing excitation/activation channels raise errors, never NaN
  filling.

### Per-experiment initial state (v3.0)
- **`write_init_state_sto.m`**: packs the first frame of each trial's
  analysis window into a 119-column UN.sto-named `.sto` (9-DOF kinematics,
  6 net joint moments via moment-arm × tendon-force summation on human0918,
  knee coordinate-limit torques, 18-muscle states, gait phases).
- **Closed loop**: identification writes `lasso.initStatePath`;
  `prepare_fresh_start`, checkpoint, `opt_result`, and the replay tests all
  honour it — each experiment group starts from *its own* dynamically
  consistent state instead of a shared `UN.sto` frame.

### Trial-folder architecture (v3.0)
- **`trial_paths.m` / `trial_paths.py`**: experiment name is always
  `basename(trialDir)`; Moco solution, IK and GRF window are auto-discovered
  (GRF disambiguated against `steady_state_summary.json`).
- **Functionised MATLAB stages**: `build_lasso_dataset(trialDir, opts)`,
  `identify_lasso_controller(trialDir, opts)`,
  `identify_lasso_stability(trialDir, opts)` (absorbs the former
  `run_kneerule` via `variant='kneerule'`), and the one-call
  **`run_lasso_pipeline(trialDir)`**.
- Per-trial products: `<trial>/moco_outputs/`, `<trial>/lasso/`
  (dataset, controller, diagnostics, `<TRIAL>_init_state.sto`),
  `<trial>/sim/` (checkpoint, `opt_result`).

### Identification and optimisation upgrades
- **Kneedle knee selection** per muscle/phase group on the Pareto front
  (replaces the `tolSelect` tolerance rule).
- **Hard box bounds [−5, 5]** on all LASSO coefficients and biases, with
  proximal projection in `sgl_fit`; CMA-ES clips the initial mean and
  samples consistently (generation-zero elites included).
- **Anatomical soft prior `Q`** (26×9): self length/force feedback = 1,
  other allowed feedback = 2, non-associated joint feedback = 10 — shapes
  structure selection without penalising the final refit.
- **Huber IRLS** on both the adaptive-weight OLS and the post-selection
  refit; optional **stability selection** (K-seed run-level bootstrap →
  π-frequency consensus mask → frozen-mask full-data refit) as an
  alternative controller variant.
- **Iterative static optimisation** (QP) determines physiologically
  accurate first-frame muscle activations from kinematics + joint moments
  (replaces the uniform 0.05 default).
- **Checkpoint / resume**: full CMA-ES state every 10 generations;
  reproducible runs via `rngSeed` + `threefry`; parallel over all cores.
- **Foot–ground contact model**: three contact spheres per foot (heel, toe,
  tip) with experimentally identified material/geometry; stance threshold
  unified at 0.02·BW; GRF visualisation originates at the moving CoP.

### Tests and verification
- Unit tests: loader round-trip (legacy + grouped), bounds handling,
  fitness safety (pure MATLAB).
- Validation tests: static optimisation, inverse dynamics, muscle-moment
  summation against the `UN.sto` fixture; Moco feature reconstruction.
- **`verify_init_state_pipeline.m`**: end-to-end self-check (pack
  completeness, per-group initial-state routing, synthetic second-group
  contrast); refactor equivalence harness (old vs new builder, bit-level).

## Changed

- **Phase parameterisation**: 5 independent sub-phase sets (116 parameters)
  → stance/swing groups (47 parameters in v2.x; variable under the grouped
  v2 format, e.g. 98 for SQR_walking).
- **Fitness**: every term non-negative by construction; effort (cost of
  transport) falls back to a 0.5 m distance only for non-positive net
  displacement; ankle hyperextension term added; per-term breakdown
  returned and negative-term warnings.
- **Cost functions**: ReLU-based for continuity.
- **CMA-ES stall handling**: soft σ-boost (×2) before IPOP restart;
  patience/restarts configurable.
- **Workers**: auto-detected from core count (was fixed 6).

## Fixed

- Audited bug bundle (PR #1): checkpoint restore, label/internal state
  permutation, inverse dynamics, LASSO solver issues.
- Knee coordinate-limit force indexing; GRF reading; coordinate-name
  pairing; first-frame `fATN` definition (force along tendon, incl. passive
  force and pennation — consistent with all later frames).

## Removed

- Legacy hand-crafted controller backend and `DEPRECATED_*` helpers.
- `UN.sto`/SCONE identification main, `tolSelect` rule, one-off sweep
  scripts, superseded `Adaptive_LASSO_*` script mains (replaced by the
  functionised pipeline).
- ~1.1 GB of intermediate Moco chunk solutions and archived non-converged
  runs (active finals migrated into `SQR_walking/moco_outputs/`).
- `foot-ground contact model optimization/` folder (separate research line).

## Migration guide (v2.0 → v3.0)

1. **Re-identify controllers**: v2.0 22×7 `.mat` files are incompatible.
   Run `run_lasso_pipeline('experiments/<TRIAL>')` on your Moco results.
2. **Run simulations**: set `trialDir` in `main.m`; results land in
   `<trial>/sim/`.  Old `opt_result_*.mat` files still replay in
   `test_single_parameter` / `evaluate_opt_result_fitness` (legacy initial
   state falls back to the `UN.sto` fixture with a warning), but **cannot
   resume CMA-ES** (model and Fmax changed).
3. **Paths**: any script referencing `Sparse Group LASSO Validation/`,
   `experiments/moco/outputs/` or `experiments/data/` must point at
   `pipelines/lasso/`, `<trial>/moco_outputs/` and `experiments/<TRIAL>/`
   respectively.

## Intermediate milestones

- **v2.x series**: grouped controller format, checkpoint/resume, iterative
  static optimisation, 18-muscle model, contact-model identification,
  fitness non-negativity.
- **v2.3**: MocoInverse measured-data front end + sEMG tracking + LASSO
  interface; Fmax alignment.
- **v2.4**: stability selection (later moved out of the default path;
  Kneedle knee selection becomes the default).
- **v3.0**: hard bounds + anatomical prior, per-experiment initial state,
  trial-folder architecture, `main.m`, full pipeline verification.

---

## Citation

> Jin W, Liu J, Zhang Q, et al. *Forward dynamics simulation of a simplified
> neuromuscular-skeletal-exoskeletal model based on the CMA-ES optimization
> algorithm: framework and case studies.* Multibody System Dynamics, 2024,
> 62(4): 525–558.

## Contact

Wei JIN — Peking University — wjin24@stu.pku.edu.cn