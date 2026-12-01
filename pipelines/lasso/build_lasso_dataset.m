function ds = build_lasso_dataset(trialDir, opts)
%BUILD_LASSO_DATASET  Convert a trial's MocoInverse results into the
%   LASSO-ready dataset (function form of the former
%   moco_inverse_to_lasso_dataset.m script).
%
%   ds = build_lasso_dataset(trialDir)
%   ds = build_lasso_dataset(trialDir, opts)
%
% The experiment name is basename(trialDir) — resolved by trial_paths.m,
% never hard-coded.  Inputs are discovered inside <trial>/moco_outputs/
% (solution, ik_radians.mot, grf_window_*.mot); outputs are written to
% <trial>/lasso/:
%   * moco_lasso_dataset.sto : SCONE UN.sto-compatible column names, for
%     extractStoMuscleFeatures.m / identify_lasso_controller.m;
%   * moco_lasso_dataset.mat : raw/clean signals, features, phases, weights,
%     meta, QC;
%   * moco_lasso_dataset_qc_*.png / .csv / _report.txt : quality checks.
%
% Processing chain (unchanged from the script version):
%   [1] read Moco solution (activation + excitation required), common time
%       grid at targetDt;
%   [2] clean muscle drives (despike + zero-phase low-pass; target = raw
%       excitation);
%   [3] compute lCEN/fATN with the PREDICTIVE model (default human0918,
%       NOT the trial's *_simbody.osim — fATN is model-dependent);
%   [4] reconstruct stance/swing + 0..4 phase labels from measured GRF;
%   [5] assemble ds, write .sto/.mat/QC, leave sampleWeight for LASSO.
%
% opts (all optional; override the defaults below):
%   solutionFile, grfFile, ikFile, modelFile, excitationFile,
%   activationFile          -> see trial_paths.m
%   grfXmlFile              ExternalLoads XML (default: auto-detect)
%   targetDt                output time step [s], default 0.01
%   muscleNames             1x18 cell, right 9 then left 9
%   cleanOpts               excitation cleaning struct (see defaults)
%   featureFilterHz         feature low-pass [Hz], default 6
%   phaseOpts               GRF/phase struct (bodyWeight auto from model)
%   excludeTimeWindows      Nx2 [s] windows to zero-weight, default []
%   edgeMargin              [s] trimmed at both ends, default 0.05
%   featureOpts             fiber-integration struct
%   makeQcPlots             default true
%
% See also trial_paths, identify_lasso_controller, run_lasso_pipeline.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));
p = trial_paths(trialDir, opts);

%% ---- paths (all derived from the trial folder) ---------------------------
repoRoot     = p.repoRoot;
solutionFile = p.solutionFile;
excitationFile = p.excitationFile;
activationFile = p.activationFile;
ikFile       = p.ikFile;
grfFile      = p.grfFile;
modelFile    = p.modelFile;
grfXmlFile   = '';
if isfield(opts, 'grfXmlFile'), grfXmlFile = opts.grfXmlFile; end

outDir = p.lassoOut;
if ~exist(outDir, 'dir'), mkdir(outDir); end
outStem = 'moco_lasso_dataset';
reportFile = fullfile(outDir, [outStem '_report.txt']);

%% ---- defaults (former CONFIG block) --------------------------------------
targetDt = 0.01;
if isfield(opts, 'targetDt'), targetDt = opts.targetDt; end

muscleNames = { ...
    'hamstrings_r','bifemsh_r','glut_max_r','iliopsoas_r','rect_fem_r', ...
    'vasti_r','gastroc_r','soleus_r','tib_ant_r', ...
    'hamstrings_l','bifemsh_l','glut_max_l','iliopsoas_l','rect_fem_l', ...
    'vasti_l','gastroc_l','soleus_l','tib_ant_l'};
if isfield(opts, 'muscleNames'), muscleNames = opts.muscleNames; end

cleanOpts = struct();
cleanOpts.lowpassHz      = 6;       % 0 disables
cleanOpts.filterOrder    = 4;
cleanOpts.doDespike      = true;
cleanOpts.medianWindow   = 5;
cleanOpts.hampelSigma    = 4;
cleanOpts.maxBurstSamples = 5;
cleanOpts.floor          = 0.01;    % must match LASSO censoring floor
cleanOpts.ceiling        = 1.0;
cleanOpts.tauAct         = 0.01;    % DGF / Millard activation time constant
cleanOpts.tauDeact       = 0.04;
if isfield(opts, 'cleanOpts'), cleanOpts = opts.cleanOpts; end

featureFilterHz = 6;
if isfield(opts, 'featureFilterHz'), featureFilterHz = opts.featureFilterHz; end

phaseOpts = struct();
if isfield(opts, 'phaseOpts'), phaseOpts = opts.phaseOpts; end
if ~isfield(phaseOpts, 'bodyWeight')
    % Derive body weight from the actual model instead of hard-coding 78 kg.
    try
        modelForMass = org.opensim.modeling.Model(modelFile);
        massState = modelForMass.initSystem();
        phaseOpts.bodyWeight = modelForMass.getTotalMass(massState) * 9.81;
        fprintf('stance threshold body weight = %.2f N (model total mass %.3f kg)\n', ...
            phaseOpts.bodyWeight, modelForMass.getTotalMass(massState));
    catch ME_mass
        warning('build_lasso_dataset:defaultBodyWeight', ...
            ['Could not read model mass from %s (%s); falling back to ' ...
             '78*9.81 N.'], modelFile, ME_mass.message);
        phaseOpts.bodyWeight = 78 * 9.81;
    end
end
% 必须与 forward_simulation.m 的 simCache.stanceTh 一致：0.02 * BW。
phaseOpts.stanceThresholdBW = 0.02;

excludeTimeWindows = [];
if isfield(opts, 'excludeTimeWindows'), excludeTimeWindows = opts.excludeTimeWindows; end
edgeMargin = 0.05;
if isfield(opts, 'edgeMargin'), edgeMargin = opts.edgeMargin; end

featureOpts = struct();
featureOpts.substepMax = 0.002;
featureOpts.equilibrateInitial = true;
featureOpts.verbose = true;
if isfield(opts, 'featureOpts'), featureOpts = opts.featureOpts; end

makeQcPlots = true;
if isfield(opts, 'makeQcPlots'), makeQcPlots = opts.makeQcPlots; end

%% ---- log ------------------------------------------------------------------
diary off;
if isfile(reportFile)
    try
        delete(reportFile);
    catch
        % 如果文件仍被其他进程占用，保留旧文件；下面的 diary 会继续追加。
    end
end
diary(reportFile);
diary on;
logCleanup = onCleanup(@() diary('off'));

fprintf('=====================================================================\n');
fprintf(' MocoInverse -> LASSO dataset builder\n');
fprintf(' trial      : %s\n', p.name);
fprintf(' repository : %s\n', repoRoot);
fprintf(' output dir : %s\n', outDir);
fprintf(' started    : %s\n', char(datetime));
fprintf('=====================================================================\n');

%% ---- 1. read MocoInverse solution ---------------------------------------
if ~isfile(solutionFile)
    error('MOSolutionNotFound', 'MocoInverse solution not found: %s', solutionFile);
end
S = read_moco_inverse_solution(solutionFile, muscleNames);
fprintf('\n[1] solution : %s\n', solutionFile);
fprintf('    time range in solution : %.4f .. %.4f s (%d samples)\n', ...
    S.time(1), S.time(end), numel(S.time));
fprintf('    activation present     : %d\n', S.hasActivation);
fprintf('    excitation present     : %d\n', S.hasExcitation);
fprintf('    coordinates in solution: %d\n', S.hasCoordinates);

% Optional extra files (only used when the solution lacks a signal).
extraExc = [];
extraAct = [];
if ~isempty(excitationFile)
    E = read_moco_inverse_solution(excitationFile, muscleNames);
    if E.hasExcitation
        extraExc = E;
        fprintf('    extra excitation file  : %s\n', excitationFile);
    end
end
if ~isempty(activationFile)
    A = read_moco_inverse_solution(activationFile, muscleNames);
    if A.hasActivation
        extraAct = A;
        fprintf('    extra activation file  : %s\n', activationFile);
    end
end

% -------------------------------------------------------------------------
% 1b. 确定公共时间网格
% -------------------------------------------------------------------------
% 所有输入（Moco 解、可选 excitation/activation 文件、IK、GRF）必须取交集：
% 否则 interp1 会在某段外推，而外推出来的 GRF/运动学没有物理意义。
starts = S.time(1);
ends   = S.time(end);
if ~isempty(extraExc), starts = max(starts, extraExc.time(1)); ends = min(ends, extraExc.time(end)); end
if ~isempty(extraAct), starts = max(starts, extraAct.time(1)); ends = min(ends, extraAct.time(end)); end
IK = [];
if ~S.hasCoordinates && isfile(ikFile)
    IK = read_sto_mot_table(ikFile);
    starts = max(starts, IK.time(1));
    ends   = min(ends, IK.time(end));
end
if isfile(grfFile)
    G0 = read_sto_mot_table(grfFile);
    starts = max(starts, G0.time(1));
    ends   = min(ends, G0.time(end));
end
if ~isfinite(starts) || ~isfinite(ends) || ends <= starts
    error('BadTimeRange', 'No overlapping time range for solution/IK/GRF.');
end
tOut = (starts:targetDt:ends).';
nT = numel(tOut);
fprintf('    LASSO time grid        : %.4f .. %.4f s, dt = %.4f s, n = %d\n', ...
    tOut(1), tOut(end), targetDt, nT);
if nT < 50
    warning('ShortDataset', 'Only %d samples; LASSO fit may be unstable.', nT);
end

%% ---- 2. activation / excitation onto the common grid -------------------
aRaw = [];
xRaw = [];
if S.hasActivation
    assert_complete_muscle_signal(S.activation, muscleNames, 'Activation');
    aRaw = interp_matrix(S.time, S.activation, tOut);
elseif ~isempty(extraAct)
    assert_complete_muscle_signal(extraAct.activation, muscleNames, 'Activation');
    aRaw = interp_matrix(extraAct.time, extraAct.activation, tOut);
end
if S.hasExcitation
    assert_complete_muscle_signal(S.excitation, muscleNames, 'Excitation');
    xRaw = interp_matrix(S.time, S.excitation, tOut);
elseif ~isempty(extraExc)
    assert_complete_muscle_signal(extraExc.excitation, muscleNames, 'Excitation');
    xRaw = interp_matrix(extraExc.time, extraExc.excitation, tOut);
end
assert_complete_muscle_signal(xRaw, muscleNames, 'Excitation');
assert_complete_muscle_signal(aRaw, muscleNames, 'Activation');

%% ---- 3. kinematics ------------------------------------------------------
if S.hasCoordinates
    qOut  = interp_matrix(S.time, S.q, tOut);
    qNamesOut = S.coordNames;
    if S.hasCoordinateVel && any(isfinite(S.qdot(:)))
        qdOut = interp_matrix(S.time, S.qdot, tOut);
    else
        qdOut = derivative_matrix(tOut, qOut);
    end
    badQd = all(~isfinite(qdOut), 1);
    if any(badQd)
        qdFallback = derivative_matrix(tOut, qOut);
        qdOut(:, badQd) = qdFallback(:, badQd);
    end
    fprintf('    kinematics source      : Moco solution /jointset values\n');
else
    if isempty(IK)
        error('NoKinematics', ...
            'Solution has no coordinates and ikFile is empty/not found: %s', ikFile);
    end
    qNamesOut = IK.labels(2:end);
    qIK = IK.data(:, 2:end);
    if IK.inDegrees
        isTrans = endsWith(qNamesOut, {'_tx','_ty','_tz'});
        for c = 1:numel(qNamesOut)
            if ~isTrans(c)
                qIK(:, c) = deg2rad(qIK(:, c));
            end
        end
    end
    qdIK = derivative_matrix(IK.time, qIK);
    qOut  = interp_matrix(IK.time, qIK, tOut);
    qdOut = interp_matrix(IK.time, qdIK, tOut);
    fprintf('    kinematics source      : %s (filtered IK)\n', ikFile);
end

if any(~isfinite(qOut(:)))
    error('BadKinematics', 'Interpolated coordinate values contain NaN/Inf.');
end
if any(~isfinite(qdOut(:)))
    error('BadKinematics', 'Interpolated coordinate speeds contain NaN/Inf.');
end

%% ---- 4. clean muscle drives --------------------------------------------
fprintf('\n[2] cleaning muscle drives (target = raw excitation, low-pass = %.2f Hz)\n', ...
    cleanOpts.lowpassHz);
[xClean, aClean, qcClean] = clean_excitation_signals(tOut, xRaw, aRaw, cleanOpts);
fprintf('    raw excitation present : %d\n', qcClean.hasRawExcitation);
fprintf('    raw activation present : %d\n', qcClean.hasRawActivation);
fprintf('    activation recon RMSE  : mean %.4f, max %.4f\n', ...
    mean(qcClean.activationReconRMSE), max(qcClean.activationReconRMSE));
[~, maxFlagIdx] = max(qcClean.pctFlaggedExcitation);
fprintf('    flagged excitation %%   : mean %.2f, max %.2f (%s)\n', ...
    mean(qcClean.pctFlaggedExcitation), ...
    qcClean.pctFlaggedExcitation(maxFlagIdx), ...
    muscleNames{maxFlagIdx});

%% ---- 5. muscle features (lCEN, fATN) -----------------------------------
fprintf('\n[3] computing muscle features with %s\n', modelFile);
F = build_lasso_features_from_kinematics(modelFile, tOut, qOut, qdOut, ...
    aClean, muscleNames, qNamesOut, featureOpts);

if featureFilterHz > 0
    fs = 1 / targetDt;
    F.lCEN = zero_phase_lowpass(F.lCEN, fs, featureFilterHz, cleanOpts.filterOrder);
    F.fATN = zero_phase_lowpass(F.fATN, fs, featureFilterHz, cleanOpts.filterOrder);
    fprintf('    feature low-pass       : %.2f Hz\n', featureFilterHz);
end

%% ---- 6. phase labels from GRF ------------------------------------------
fprintf('\n[4] reconstructing gait phases from GRF + pelvis/calcn COM\n');
phaseOpts.grfXmlFile = grfXmlFile;
comX = compute_com_x_from_kinematics(modelFile, tOut, qOut, qdOut, qNamesOut);
P = detect_stance_from_grf(grfFile, tOut, comX, phaseOpts);
fprintf('    GRF file               : %s\n', P.file);
fprintf('    right vertical column  : %s\n', P.rightColumn);
fprintf('    left  vertical column  : %s\n', P.leftColumn);
fprintf('    stance threshold       : %.4f BW = %.2f N\n', ...
    P.thresholds.stanceThresholdBW, P.thresholds.stanceThresholdN);
fprintf('    right stance fraction  : %.3f\n', mean(P.stanceR));
fprintf('    left  stance fraction  : %.3f\n', mean(P.stanceL));
fprintf('    right phase-0 onsets   : %d\n', numel(P.eventsR));

%% ---- 7. valid mask / sample weights ------------------------------------
validMask = true(nT, 1);
validMask(1:min(nT, max(1, round(edgeMargin / targetDt)))) = false;
validMask(max(1, nT - round(edgeMargin / targetDt) + 1):end) = false;

allFinite = all(isfinite([xClean, aClean, F.lCEN, F.fATN]), 2);
validMask = validMask & allFinite;

if ~isempty(excludeTimeWindows)
    for r = 1:size(excludeTimeWindows, 1)
        validMask(tOut >= excludeTimeWindows(r, 1) & ...
                  tOut <= excludeTimeWindows(r, 2)) = false;
    end
end
if nnz(validMask) < 100
    warning('FewValidSamples', ...
        'Only %d valid samples; check excludeTimeWindows / edgeMargin.', nnz(validMask));
end
sampleWeight = double(validMask);

%% ---- 8. assemble and save ----------------------------------------------
ds = struct();
ds.meta = struct( ...
    'created', char(datetime), ...
    'experimentName', p.name, ...
    'trialDir', p.trialDir, ...
    'solutionFile', solutionFile, ...
    'excitationFile', excitationFile, ...
    'activationFile', activationFile, ...
    'ikFile', ikFile, ...
    'grfFile', grfFile, ...
    'grfXmlFile', P.xmlFile, ...
    'modelFile', modelFile, ...
    'targetDt', targetDt, ...
    'targetSource', qcClean.targetSource, ...
    'cleanOpts', cleanOpts, ...
    'featureFilterHz', featureFilterHz, ...
    'phaseOpts', phaseOpts, ...
    'excludeTimeWindows', excludeTimeWindows, ...
    'edgeMargin', edgeMargin, ...
    'unitConvention', 'radians, metres, seconds');
ds.time        = tOut;
ds.muscleNames = muscleNames;
ds.rawActivation = aRaw;
ds.rawExcitation = xRaw;
ds.activation  = aClean;
ds.excitation  = xClean;
ds.lCEN        = F.lCEN;
ds.fATN        = F.fATN;
ds.q           = qOut;
ds.qdot        = qdOut;
ds.qNames      = qNamesOut;
ds.phase = struct( ...
    'stanceR', P.stanceR, 'stanceL', P.stanceL, ...
    'contactR', P.contactR, 'contactL', P.contactL, ...
    'stateR', P.stateR, 'stateL', P.stateL, ...
    'forceR', P.forceR, 'forceL', P.forceL, ...
    'thresholds', P.thresholds, ...
    'eventsR', P.eventsR, 'eventsL', P.eventsL, ...
    'comX', P.comX);
ds.validMask    = validMask;
ds.sampleWeight = sampleWeight;
ds.qc = struct('cleaning', qcClean, 'features', F.diagnostics, 'phase', P.thresholds);

stoFile = fullfile(outDir, [outStem '.sto']);
matFile = fullfile(outDir, [outStem '.mat']);
write_lasso_dataset_sto(stoFile, ds);
save(matFile, 'ds', '-v7.3');

% ---- QC CSV + figures ---------------------------------------------------
qcTable = array2table([qcClean.stats, (1:numel(muscleNames)).'], ...
    'VariableNames', [qcClean.statNames, {'muscleIndex'}]);
qcTable = addvars(qcTable, muscleNames(:), 'Before', 1, 'NewVariableNames', 'muscle');
writetable(qcTable, fullfile(outDir, [outStem '_qc.csv']));

if makeQcPlots
    try
        plot_moco_lasso_dataset_qc(ds, outDir, outStem);
    catch ME
        warning('QcPlotFailed', 'QC plotting failed: %s', ME.message);
    end
end

fprintf('\n[5] saved\n');
fprintf('    dataset .sto : %s\n', stoFile);
fprintf('    dataset .mat : %s\n', matFile);
fprintf('    QC csv       : %s\n', fullfile(outDir, [outStem '_qc.csv']));
fprintf('    report       : %s\n', reportFile);
fprintf('\nNext step: identify_lasso_controller(''%s'')\n', p.trialDir);
fprintf('=====================================================================\n');

diary off;
end

%% ======================= local helpers ==================================
function assert_complete_muscle_signal(M, names, label)
if isempty(M)
    error(['Missing' label], ...
        '%s is empty. Expected columns for: %s.', ...
        label, strjoin(names, ', '));
end
if size(M, 2) ~= numel(names)
    error(['Missing' label], ...
        '%s has %d columns, expected %d (%s).', ...
        label, size(M, 2), numel(names), strjoin(names, ', '));
end

missing = names(~any(isfinite(M), 1));
if ~isempty(missing)
    error(['Missing' label], ...
        '%s is completely missing for: %s.', ...
        label, strjoin(missing, ', '));
end

bad = names(any(~isfinite(M), 1));
if ~isempty(bad)
    error(['NonFinite' label], ...
        '%s contains NaN/Inf for: %s.', ...
        label, strjoin(bad, ', '));
end
end

function Y = interp_matrix(tSrc, M, tOut)
%INTERP_MATRIX  Column-wise linear interpolation, NaN-safe at edges.
if isempty(M)
    Y = [];
    return;
end
tSrc = tSrc(:);
nCol = size(M, 2);
Y = nan(numel(tOut), nCol);
[tSrc, ord] = sort(tSrc);
M = M(ord, :);
for c = 1:nCol
    v = M(:, c);
    good = isfinite(v);
    if ~any(good)
        continue;
    end
    if nnz(good) == 1
        Y(:, c) = v(find(good, 1));
    else
        Y(:, c) = interp1(tSrc(good), v(good), tOut, 'linear', 'extrap');
    end
end
end

function D = derivative_matrix(t, Q)
%DERIVATIVE_MATRIX  Central-difference speed, one column at a time.
D = nan(size(Q));
for c = 1:size(Q, 2)
    D(:, c) = gradient(Q(:, c), t);
end
end