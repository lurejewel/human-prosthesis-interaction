# Predictive Forward Simulation of Human Walking
*A Reflex-Based Musculoskeletal Model Optimised via CMA-ES*

**English** | [简体中文](README.zh-CN.md)

## Overview

This repository provides a predictive, experimental-data-free forward dynamic
simulation framework for human walking.  A lower-limb musculoskeletal model is
driven by a muscle-reflex controller whose parameters are tuned by the Covariance
Matrix Adaptation Evolution Strategy (CMA-ES).  No motion capture data or
predefined joint trajectories are required.

**Active controller (v2.1)** — the reflex controller is a **LASSO-informed
sparse linear phase controller** where each gait phase (or phase group) uses a
learned 20 × 9 coefficient matrix.  The LASSO controller is initialised from
experimental data and then refined by CMA-ES inside the forward-dynamics loop.

> **Legacy (v1.0):** a hand-crafted physiological controller with 28 optimisable
> parameters was used in earlier versions.  It has been **fully deprecated** —
> the parameter definitions file (`DEPRECATED_muscle_reflex_param_defs.m`) and
> the legacy excitation code in `cal_muscle_excitation.m` are retained for
> reference only and are no longer functional.

> **Also deprecated (renamed with a `DEPRECATED_` prefix, reference only):**
> `DEPRECATED_run_B30_outer.py` — early 30 s B30 outer-loop driver, superseded
> by `run_B30_continue.py`; it has a known shared-segment race because the
> parallel chunk solves share `pipelines/moco/outputs/segments/` (see
> [`docs/30s_continuation_runbook.md`](docs/30s_continuation_runbook.md));
> `functions/utils/DEPRECATED_determine_gait_phase_from_motion.m` — uses the
> obsolete 3-argument `cal_gait_phase` API and missing `subject01` assets;
> `functions/utils/DEPRECATED_read_trc_file.m` — legacy `.trc` visualization
> with missing assets.  None of these is part of an active pipeline.
> The legacy `UN.sto` / SCONE identification path (`Adaptive_LASSO_StanceSwing.m`)
> was **removed** in v3.0; `UN.sto` survives only as a test fixture
> (`tests/fixtures/UN.sto`).  The measured-data MocoInverse pipeline is the
> sole identification front end.

---

## Key Components

| Module | Description |
|--------|-------------|
| **Musculoskeletal Model** | 9 DOF (lower limbs + pelvis), 18 Hill-type muscles (9 per leg). Forward-dynamic simulation via OpenSim. Supported models: `human0918` (18 muscles, active). |
| **Static Optimisation** | Iterative QP solver determines physiologically accurate initial muscle activations from first-frame kinematics and joint moments, replacing the uniform 0.05 default. |
| **Gait Phase Detection** | Real-time per-leg phase identification (5 phases: Early Stance, Late Stance, Liftoff, Swing, Landing). |
| **Muscle Reflex Controller** | LASSO sparse linear per-phase model with optional **grouped format** (v2): phases sharing the same controller reference a single `beta`/`bias`/`mask`, eliminating parameter duplication. Legacy hand-crafted controller is deprecated. |
| **Structure Identification (stability)** | K random seeds × run-level bootstrap → per-entry selection frequency π → consensus 0-1 mask (majority vote) → frozen-mask refit on the full data. The 0-1 map is hard-frozen for CMA-ES; coefficients are only the initial guess. See [`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md). |
| **Optimisation (IPOP-CMA-ES)** | Restart strategy with soft sigma-boost before restart; population size doubles on restart. Parallelised over all available cores. Reproducible via `rngSeed` + `threefry`. |
| **Fitness Evaluation** | Multi-objective: gait completeness, velocity tracking, joint hyperextension (knee + ankle), GRF ceiling, metabolic effort. Every term is non-negative by construction: the effort term (cost of transport) keeps the old expression `metabolic/(mass*distance)` for ANY positive forward displacement, and falls back to a 0.5 m distance only when the net displacement is ≤ 0, so a fall/backward drift can never become a negative cost. `measure_simResults` also returns the per-term breakdown and warns if any term goes negative. |
| **Checkpoint / Resume** | Full-state checkpoint saved every 10 generations. Resume from crash or intentional stop by setting `resumeFromCheckpoint = true`. |

---

## Code Structure

```
.
├── main.m   % Main entry: set trialDir, run CMA-ES
├── assets/                                         % Marker sets, IK/ID data, muscle CSV
├── model/                                          % OpenSim .osim model + geometry
│   ├── human0918.osim                              %   18-muscle predictive model (active)
│   └── ...                                         %   legacy / prosthesis variants
├── functions/
│   ├── core/          % Simulation pipeline, CMA-ES, controllers, SO, fitness
│   └── utils/         % I/O helpers, checkpoint, vector conversion
├── pipelines/                                      % Shared pipeline code (all stages)
│   ├── preprocess/    % GRF/IK/sEMG filtering masters + setup_group_pipeline.py
│   ├── moco/          % MocoInverse solver (moco_inverse.py) + B-form outer loop
│   └── lasso/         % trial_paths.m, build_lasso_dataset.m,
│                      % identify_lasso_controller.m, identify_lasso_stability.m,
│                      % run_lasso_pipeline.m, fitting helpers, write_init_state_sto.m
├── experiments/<TRIAL>/                       % Self-contained experiment groups
│   ├── (raw .trc/.mot/.csv, *_simbody.osim, copied pipeline scripts)
│   ├── steady_state_summary.json                   %   analysis window
│   ├── moco_outputs/                               %   Moco solution, ik_radians, grf_window
│   ├── lasso/                                      %   dataset, controller, <TRIAL>_init_state.sto
│   └── sim/                                        %   CMA-ES checkpoint, opt_result
├── results/                                        % Legacy archive (pre-refactor outputs)
├── tests/                                          % Unit + validation tests; fixtures/UN.sto
├── docs/                                           % Format specifications
└── README.md
```

**Experiment name is never hard-coded**: `trial_paths.m` (MATLAB) and
`trial_paths.py` (Python) both derive it from `basename(trialDir)`.  Switch
groups by changing only `trialDir` in the demo / pipeline calls.

---

## Requirements

| Software | Version / Notes |
|----------|-----------------|
| **MATLAB** | R2024b recommended |
| Parallel Computing Toolbox | required for `parfor` |
| Optimization Toolbox | required for `quadprog` (iterative static optimisation) |
| **OpenSim** | 4.0 or later, with the MATLAB API configured |

> **OpenSim-MATLAB Interface**
> Instructions for configuring the OpenSim-MATLAB interface can be found at:
> https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53089380/Scripting+with+Matlab
> After successful configuration, OpenSim classes (e.g. `org.opensim.modeling.*`)
> should be accessible directly from MATLAB.

---

## How to Run

### 1. Full optimisation (IPOP-CMA-ES)

```matlab
main
```

On a fresh start, the script:
1. Reads initial kinematics and joint moments from `UN.sto` (first frame).
2. Runs **iterative static optimisation** to compute physiologically accurate
   initial muscle activations (`a_opt`) via convex QP.
3. Initialises the LASSO controller and CMA-ES.
4. Iterates until stall criteria are met, injecting `a_opt` at every particle
   reset.

Results are automatically checkpointed every 10 generations and saved to
`results/opt_result_*.mat` on completion.  Set `resumeFromCheckpoint = true`
to restart from the last saved snapshot (`results/checkpoint.mat`).
The checkpoint stores the full CMA-ES internal state, loop bookkeeping,
and all immutable configuration — resume is fully transparent.

### 2. Quick single-parameter test

```matlab
test_single_parameter
```

Loads a previously saved `result.bestPara`, runs **one** forward simulation
(with static-optimisation initial activations), prints the fitness breakdown
(completeness / velocity / knee / ankle / GRF / effort), and displays
diagnostic figures (joint angles, pelvis trajectory, gait phases, muscle
excitations, GRF, joint torques, gait-cycle-normalised plots).
Optionally plays a 3D visualisation of the gait.

Lightweight alternative (no plots, no 3D, just the fitness terms):

```matlab
tests/evaluate_opt_result_fitness
```

### 3. Static optimisation validation (standalone)

```matlab
test_static_optimization_validation
```

Compares QP-computed initial muscle activations against the UN.sto reference:
scatter plot, grouped bar chart, joint moment reconstruction, and convergence
history.  Useful for verifying the static optimisation setup independently of
the full simulation pipeline.

### 4. Inverse dynamics & muscle moment validation

```matlab
test_inverse_dynamics_validation
test_muscle_moment_summation
```

Validates the OpenSim inverse dynamics pipeline and confirms that summed
individual muscle moments match net joint moments from the reference simulation.

### 5. LASSO controller round-trip test

```matlab
test_lasso_reflex_controller
```

Pure-MATLAB (no OpenSim) test of the LASSO controller loader/unpacker round-trip
for both legacy per-phase and grouped controller formats.

### 6. MocoInverse → LASSO (measured Vicon/GRF/sEMG data)

Each experiment group is a self-contained trial folder under
`experiments/` (e.g. `SQR_walking`, `JW_walking1p0`).  After the Moco
stage has produced `<trial>/moco_outputs/`, run the LASSO stage with ONE
call — the experiment name is `basename(trialDir)`, resolved automatically
by `trial_paths.m`:

```matlab
addpath(genpath('pipelines'))
run_lasso_pipeline('experiments/JW_walking1p0')
% = build_lasso_dataset(trialDir)  ->  <trial>/lasso/moco_lasso_dataset.*
% + identify_lasso_controller(trialDir)
%     -> <trial>/lasso/lasso_controller.mat  (with lasso.initStatePath)
%     -> <trial>/lasso/<TRIAL>_init_state.sto  (first frame, UN.sto-named columns)
```

Then set `trialDir` in the demo to the same folder and run CMA-ES; the demo
reads `<trial>/lasso/lasso_controller.mat` and writes checkpoint/opt_result
to `<trial>/sim/`.

The 20 features are 9 normalised fibre lengths + 9 normalised MTU forces of the
same-side muscles, plus `pelvis_tilt` and `pelvis_tilt_u`.  Hip / knee / ankle
angles and velocities are deliberately **not** features.

The full-data identification uses per-muscle/phase knee selection, hard
`[-5,5]` bounds for beta and bias, and a `20×9` soft penalty matrix `Q`:
self length/force feedback = 1, other muscle feedback = 2, and pelvis
tilt/velocity = 2 for the hip muscles (`hamstrings`, `glut_max`, `iliopsoas`,
`rect_fem`) and 10 otherwise.  `Q` affects structure selection, not the final
unpenalised refit.  Every selected gain and bias is printed;
`<trial>/lasso/lasso_sparsity_knee.png` shows the Pareto paths.

Two details of the fit are worth knowing:

- **Phase grouping uses the target frame.**  Design row `j` holds the features
  of raw frame `j` and the excitation of raw frame `j + delaySteps`, and it is
  grouped by `state(j + delaySteps)`.  This matches the SCONE reference
  controller, which evaluates its `ConditionalController`s at the time the
  excitation is produced while reading sensors from `delaySteps` earlier:
  `excitation(j+d) = f_group(state(j+d))(features(j))`.  The online controller
  uses the same convention, so the fitted model and the deployed one agree.
- **Fully censored (muscle, phase) cells are short-circuited.**  When every
  sample of a cell sits at or below the floor `c`, no observation carries
  information about the latent excitation and the exact solution is `beta = 0`,
  `bias = c`, which makes the clipped prediction identically `c`.

`build_lasso_dataset.m` reconstructs `fiber_length_norm` / `mtu_force_norm`
with `human0918.osim` (the predictive model, NOT the trial's `*_simbody.osim`),
rebuilds stance/swing from GRF, and cleans the raw excitation (Hampel
despike + zero-phase low-pass).  The Moco solution must contain excitation;
if it is missing the interface errors instead of reconstructing it.  See
[`docs/MOCOINVERSE_LASSO_INTERFACE.md`](docs/MOCOINVERSE_LASSO_INTERFACE.md) and
[`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md).

### 7. Optional: multi-seed consensus structure identification (stability selection)

```matlab
identify_lasso_stability('experiments/SQR_walking')                 % majority consensus
identify_lasso_stability('experiments/SQR_walking', struct('variant','kneerule'))
```

On the same experimental data and with the same identification program
(hyper-parameters unchanged), `nSeeds` (default 20) random seeds resample the
**gait runs** with replacement.  Each seed runs the adaptive LASSO once,
yielding K 20×9 0-1 structures.  A **majority vote** over the per-entry selection
frequency π gives the consensus mask — "13 of 20 seeds converge to the same
framework, so take it" is exactly the π ≥ 0.5 special case (13/20 > 0.5, every
entry covered by a majority).  Finally the mask is frozen on the **full data**
and only the coefficients are re-estimated.

- The 0-1 map is a **hard constraint**: `unpack_lasso_reflex_params` forces
  `beta(~mask)=0` at every frame, so CMA-ES can only change the values of the
  entries that are present;
- The coefficients are only CMA-ES's **initial guess** (the real2sim gap is
  absorbed by the optimisation);
- If the largest agreement cluster falls below `minDominantFraction`
  (default 0.6), the data has no uniquely identifiable structure and the script
  warns instead of forcing a choice.

Outputs `<trial>/lasso/lasso_controller_consensus.mat` (usable directly as the
demo's `motionData`) and `<trial>/lasso/lasso_stability_diagnostics.mat`
(π, Jaccard, clusters, per-seed masks, …).  `variant='kneerule'` reproduces the
old run_kneerule preset (stability rule + π ≥ 0.7 + per-muscle-group Kneedle)
and suffixes the output filenames with `_kneerule`.  See
[`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md).

---

## Controller Modes

The controller type is detected automatically by `ModelInfo.read_muscleReflex_array`:

| Mode | How to activate | Optimised parameter count |
|------|----------------|---------------------------|
| **LASSO sparse linear** (active) | Set `reflexParamMap` and `reflexTemplate` (loaded from `results/lasso_controller_result.mat`) | Variable — sum over groups of `nnz(mask{g}) + 9` |
| **Legacy hand-crafted** (deprecated) | No longer functional; code retained for reference only | 28 (fixed) |

The LASSO path is active in the current `main.m`.

### LASSO controller: grouped vs. legacy format

The loader supports two LASSO struct formats:

| Format | Field | Description |
|--------|-------|-------------|
| **Grouped (v2)** ✅ recommended | `lasso.groups(g).beta/bias/mask/phases/label` | Controllers defined per **group**; phases sharing the same controller reference one parameter set — no duplication |
| **Legacy (v1)** | `lasso.beta{p}`, `lasso.bias{p}`, `lasso.mask{p}` | Per-phase cell arrays (`nPhases × 1`) |

In grouped mode, `initPara` contains only `nGroups` sets of parameters.
The unpacker expands them to per-phase `beta`/`bias` cells at runtime.
See [`docs/LASSO_CONTROLLER_FORMAT.md`](docs/LASSO_CONTROLLER_FORMAT.md) for the
complete `.mat` file specification.

---

## Simulation and Optimisation Settings (configurable in the demo)

| Parameter | Default | Notes |
|-----------|---------|-------|
| Target walking speed | 1.0 m/s | |
| Simulation duration | 10 s | |
| Integration time step | 0.005 s | |
| Static optimisation (SO) max iterations | 10 | inner QP loop |
| SO convergence tolerance | 1e-4 | infinity-norm of activation change |
| SO activation bounds | [0.01, 1.0] | |
| `sigma` (CMA-ES initial step) | 0.02 | |
| `rngSeed` | 2026 | `threefry` generator for reproducibility |
| `softPatience` | 30 gens | stall before soft sigma boost (×2.0) |
| `patience` | 100 gens | stall before IPOP restart |
| `maxRestarts` | 3 | IPOP restarts before hard stop |
| `minImprovement` | 1e-12 | minimum fitness delta to count as improvement |
| `gMax` | 2000 | absolute generation cap |
| Parallel workers | `feature('numcores')` | auto-detected |

The optimisation terminates when:
- No fitness improvement occurs for `softPatience` generations → a **soft
  sigma boost** (×`sigmaBoostFactor`) is applied once.
- If stalling continues for `patience` generations → an **IPOP restart** is
  triggered (population doubled, mean reset to best-so-far).
- After `maxRestarts` IPOP restarts with no further improvement, or when
  `gMax` generations are reached, optimisation stops.

---

## Output Files

| Directory | File pattern | Contents |
|-----------|-------------|----------|
| `results/` | `opt_result_yyyy-mm-dd_HH-MM-SS.mat` | `result` struct: `bestFit`, `bestPara`, `fitHistory`, `timeHistory`, controller metadata, `bestReflexParams` |
| `results/` | `checkpoint.mat` | Full CMA-ES state + loop bookkeeping for crash recovery (overwritten every 10 gens) |
| `results/` | `lasso_controller_result.mat` | LASSO controller definition (input to the demo) |
| `results/` | `lasso_controller_result_moco_consensus.mat` | Consensus (stability) controller; frozen 0-1 map + `identification`/`stability` metadata |
| `results/` | `lasso_stability_diagnostics.mat` | Per-seed masks, π, Jaccard/clusters, frozen-mask refit + unfrozen reference fit |
| `results/` | `lasso_stability_checkpoint.mat` | Resume point of the multi-seed identification |
| `results/` | `lasso_stability_*.png` | Stability diagnostics figures |
| `results/` | `sim_result_*.sto` | State histories (optional, when `simConfig.saveSTO = 1`) |
| `results/` | `opensim*.log` | OpenSim runtime logs |

---

## Scope and Limitations

- Focused on **level-ground, steady-state walking** at 1.0 m/s
- Initial kinematics and joint moments are read from `UN.sto` (a pre-computed
  SCONE reference simulation); the static optimisation depends on this file
- Reflex parameters are **bilaterally symmetric** (left and right legs share
  the same controller parameters)
- Upper-body dynamics are not included
- The LASSO controller requires a pre-fitted `.mat` file; it does **not**
  perform LASSO regression inside the optimisation loop
- The legacy hand-crafted reflex controller (v1.x) is **fully deprecated**
  and no longer functional
- The active model is `human0918` (18 muscles, 9 per leg); `human0714`
  (14 muscles, 7 per leg) is retained for legacy compatibility

---

## Recent Changes (v3.0)

v3.0 restructured the framework into a **multi-experiment-group,
measured-data-driven** pipeline: each group is a self-contained trial folder
(`experiments/<TRIAL>/`) whose name is derived automatically from the directory
name; LASSO identification gained hard [−5,5] bounds and an anatomical soft
prior; each group starts from its own first-frame initial state
(`initStatePath` closed loop); the entry point was renamed to `main.m`.  The
complete v2.0 → v3.0 changes are in [`CHANGELOG.md`](CHANGELOG.md).

## Recent Changes (v2.3)

v2.3 adds an **experimental-data-informed front end** on top of the v2.2
predictive core.  The core itself is unchanged: `human0918` (18 muscles,
9/leg), 26-feature grouped LASSO controller, IPOP-CMA-ES, checkpoint/resume.

- **MocoInverse integration** (`pipelines/moco/`): Python/OpenSim Moco
  scripts now solve MocoInverse on measured Vicon/GRF data, optionally with
  sEMG tracking, and export full solutions (activation/excitation,
  residual/reserve actuators), summaries, IK/GRF windows and segment-level
  diagnostics.  Key scripts are `moco_inverse.py`, `moco_env_check.py` and
  `read_moco_results.m`.
- **sEMG tracking with adjustable scale factors**: added the reverse-scaled
  B-form control tracking goal `(e - s·u)²` (with `g = 1/s`) alongside the
  original A-form `(u - g·e)²`, implemented by the
  `MocoReverseScaledControlTrackingGoal` plugin.  Each tracked muscle has
  its own scale `s`, which can be fixed (`--emg-s-values`), initialised from
  a previous solution, or updated by the outer closed-form loop
  (`s_i = Σ e_i u_i / Σ u_i²`, clipped to 0.5–2).  This makes the
  EMG-informed trajectory less sensitive to the EMG/activation amplitude
  mismatch and provides an explicit, interpretable scaling parameter.
- **MocoInverse → LASSO interface**: new `.m` pipeline
  [`moco_inverse_to_lasso_dataset.m`](<pipelines/lasso/build_lasso_dataset.m>)
  converts Moco results + IK + GRF into a SCONE-style LASSO dataset:
  - requires complete excitation and activation for all 18 muscles
    (missing channels raise `MissingExcitation` / `MissingActivation`,
    not NaN filling);
  - reconstructs `fiber_length_norm` / `mtu_force_norm` with
    `human0918.osim` and sub-stepped fibre-length integration;
  - rebuilds the exact `cal_gait_phase.m` 0..4 phases from 0.02·BW GRF plus
    pelvis/calcn COM (no hysteresis or percentage heuristics);
  - cleans raw excitation with Hampel despiking + zero-phase low-pass;
  - writes `moco_lasso_dataset.sto`, `moco_lasso_dataset.mat`, QC figures
    and `sampleWeight` for seam/invalid samples.
- **New Moco-specific LASSO main**:
  [`Adaptive_LASSO_MocoInverse.m`](<pipelines/lasso/identify_lasso_controller.m>)
  fits the per-phase adaptive LASSO with sample weights and Huber IRLS
  (both on the initial OLS and on the post-selection refit), and writes
  `results/lasso_controller_result_moco.mat`.  The old
  `UN.sto → Adaptive_LASSO_StanceSwing.m` path is untouched.
- **Model update (2026-11)**: all `human0918.osim` muscle
  `max_isometric_force` values were doubled, now matching
  `SQR_simbody.osim`.  Code reads Fmax dynamically; normalized `lCEN` /
  `fATN` features are invariant under a uniform Fmax scaling, but the
  absolute force capacity changes forward dynamics and static optimisation.
  Old checkpoints/optimisation results should not be resumed and CMA-ES
  must be retuned.  See
  [`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md)
  §14.
- **Validation and documentation**: added
  [`test_moco_feature_reconstruction.m`](tests/test_moco_feature_reconstruction.m)
  for the fibre-length reconstruction, plus
  [`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md)
  and [`docs/MOCOINVERSE_LASSO_INTERFACE.md`](docs/MOCOINVERSE_LASSO_INTERFACE.md)
  for the end-to-end workflow, parameter tables and troubleshooting.

## Recent Changes (v2.4) — multi-seed consensus structure identification

v2.4 adds stability selection to the LASSO front end, addressing the question
of whether the 0-1 structure is trustworthy at all.  The core (`human0918`,
26-feature grouped controller, IPOP-CMA-ES, checkpoint/resume) is unchanged.

- **New capability**:
  [`Adaptive_LASSO_MocoInverse_Stability.m`](<pipelines/lasso/identify_lasso_stability.m>)
  uses `nSeeds` random seeds to run-level bootstrap the gait runs; each seed
  runs the same adaptive LASSO once, a majority vote over the per-entry
  selection frequency π gives the consensus 0-1 structure, and the mask is
  then frozen on the full data to re-estimate the coefficients.  Output:
  `results/lasso_controller_result_moco_consensus.mat`.
- **Sparsity analysis**:
  [`analyze_lasso_sparsity.m`](<pipelines/lasso/analyze_lasso_sparsity.m>)
  quantifies "how much error does one more non-zero entry buy" (lambda-path
  marginal return + π-threshold sweep + `tolSelect` sweep) and locates the knee
  with the Kneedle criterion: **λ-path knee = 2–3 entries/muscle**, **π-threshold
  knee = 175 parameters (π ≥ 0.70)**.  Conclusion: stability selection at π ≥ 0.7
  gives **175** parameters (29 % fewer than the 247 of majority voting, leaving
  RMSE +8.5 %), see `results/lasso_sparsity_tradeoff.png` and
  `results/lasso_controller_result_moco_consensus_pi70.mat`.
- **Fit-quality visualisation**:
  [`plot_lasso_fit_quality.m`](<pipelines/lasso/plot_lasso_fit_quality.m>)
  plots measured vs predicted excitation for the 9 right-leg muscles (full 30 s,
  3 s zoom, per-muscle RMSE bars); the 175- and 247-parameter prediction curves
  are visually almost indistinguishable.  There is also
  [`plot_controller_fit_quality.m`](<pipelines/lasso/plot_controller_fit_quality.m>),
  which reads **any** controller `.mat` directly (no diagnostics file needed) and
  rebuilds the same three figures.
- **Resampling comparison**:
  [`compare_bootstrap_resampling.m`](<pipelines/lasso/compare_bootstrap_resampling.m>)
  shows that i.i.d. resampling systematically inflates stability (Jaccard
  0.67/0.75 vs run-level 0.53/0.59) without changing nnz.
- **Refactor**: `fit_adaptive_lasso_phase_model.m` was split into
  [`load_lasso_design_matrices.m`](<pipelines/lasso/load_lasso_design_matrices.m>)
  + [`fit_adaptive_lasso_core.m`](<pipelines/lasso/fit_adaptive_lasso_core.m>),
  with the original kept as a thin wrapper (signature, defaults and output
  fields all unchanged).  Equivalence is verified item by item against a
  pre-refactor baseline (tolerance 1e-12) by
  [`tests/check_lasso_refactor_equivalence.m`](tests/check_lasso_refactor_equivalence.m).
- **`sgl_fit.m`**: the per-solve summary print is now gated by `opts.verbose`
  (the K×60-lambda ensemble runs no longer flood the console; the numbers are
  completely unchanged).
- **Tests**: [`tests/test_lasso_stability_identification.m`](tests/test_lasso_stability_identification.m)
  covers the "13/20 so take it" majority-vote property, the π = 0.5 tie-break,
  bootstrap reproducibility, end-to-end structural invariants on synthetic
  data, and the loader round-trip.
- **Documentation**:
  [`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md)
  (reference manual),
  [`docs/STABILITY_IDENTIFICATION_EXPLAINED.md`](docs/STABILITY_IDENTIFICATION_EXPLAINED.md)
  (from scratch: vocabulary, worked example, per-step inputs/outputs, parameter
  handbook, FAQ),
  [`docs/LASSO_SPARSITY_ANALYSIS_ARCHIVE.md`](docs/LASSO_SPARSITY_ANALYSIS_ARCHIVE.md)
  (paper material: sparsity curves, knees, relation to Meunier 1993),
  [`docs/REFLEX_CONTROLLER_INTERPRETATION.md`](docs/REFLEX_CONTROLLER_INTERPRETATION.md)
  (physiological reading of `y = Xβ + b`: feedback channels + CPG + phase
  modulation).

## Planned Extensions

- **Independent reflex parameters for left and right muscles**
- **Extended musculoskeletal models** with additional muscle actuators
- **Human-prosthesis coupled models**
- **Additional motor tasks** beyond walking (slope walking, running, stair
  climbing)

---

## Citation

If you use this code in your research, please cite the corresponding publication:

> Jin W, Liu J, Zhang Q, et al. *Forward dynamics simulation of a simplified
> neuromuscular-skeletal-exoskeletal model based on the CMA-ES optimization
> algorithm: framework and case studies.* Multibody System Dynamics, 2024,
> 62(4): 525–558.

---

## Contact

Wei JIN — Peking University — wjin24@stu.pku.edu.cn
