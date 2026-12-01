function [R, lasso] = identify_lasso_stability(trialDir, opts)
%IDENTIFY_LASSO_STABILITY  Multi-seed stability selection of the LASSO
%   reflex 0-1 structure for one trial (function form of the former
%   Adaptive_LASSO_MocoInverse_Stability.m; also absorbs run_kneerule.m).
%
%   [R, lasso] = identify_lasso_stability(trialDir)
%   [R, lasso] = identify_lasso_stability(trialDir, opts)
%
% K random seeds = K run-block bootstraps of the same dataset; per-entry
% selection frequency Pi -> consensus mask -> frozen-mask full-data refit.
%
% Inputs:  <trial>/lasso/moco_lasso_dataset.sto/.mat (build_lasso_dataset)
% Outputs (all inside <trial>/lasso/):
%   lasso_controller_consensus.mat      controller (grouped v2, loader-ready,
%                                       carries lasso.initStatePath)
%   lasso_stability_diagnostics.mat     per-seed masks/RMSE, Pi, Jaccard, ...
%   lasso_stability_checkpoint.mat      resume point
%   lasso_stability_*.png               diagnostic figures
%
% opts (optional):
%   variant        'consensus' (default) or 'kneerule'.  'kneerule' applies
%                  the former run_kneerule preset: consensusRule='stability',
%                  piThreshold=0.7, per-muscle-group Kneedle knee selection,
%                  and *_kneerule file names.
%   fitOptions     struct overriding identification settings (shared by all
%                  seeds; must match identify_lasso_controller for comparisons)
%   ensemble       struct overriding ensemble settings (nSeeds, baseSeed,
%                  resampleMode, consensusRule, piThreshold, ...)
%   outFile/diagFile/checkpointFile   explicit output paths
%   makeFitPlots   default true
%   resumeFromCheckpoint  default false
%
% See also build_lasso_dataset, identify_lasso_controller,
%          lasso_stability_identification, make_knee_selection_controller.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));
p = trial_paths(trialDir, opts);

datasetSto = fullfile(p.lassoOut, 'moco_lasso_dataset.sto');
datasetMat = fullfile(p.lassoOut, 'moco_lasso_dataset.mat');

variant = 'consensus';
if isfield(opts, 'variant'), variant = opts.variant; end
suffix = '';
if strcmp(variant, 'kneerule'), suffix = '_kneerule'; end

outMat  = fullfile(p.lassoOut, ['lasso_controller_consensus' suffix '.mat']);
diagMat = fullfile(p.lassoOut, ['lasso_stability_diagnostics' suffix '.mat']);
ckptMat = fullfile(p.lassoOut, ['lasso_stability_checkpoint' suffix '.mat']);
if isfield(opts, 'outFile'),  outMat  = opts.outFile;  end
if isfield(opts, 'diagFile'), diagMat = opts.diagFile; end
if isfield(opts, 'checkpointFile'), ckptMat = opts.checkpointFile; end

logFilePath = fullfile(p.lassoOut, ['identify_lasso_stability' suffix '.log']);
if isfile(logFilePath), delete(logFilePath); end
diary(logFilePath);
diary on;
logCleanup = onCleanup(@() diary('off'));

fprintf('=====================================================================\n');
fprintf(' Multi-seed stability identification of the LASSO reflex structure\n');
fprintf(' trial   : %s   variant: %s\n', p.name, variant);
fprintf(' started : %s\n', char(datetime));
fprintf('=====================================================================\n');

%% ---- identification settings: SHARED by every seed --------------------
fitOptions = struct();
fitOptions.gamma            = 1;
fitOptions.epsilonOLS       = 1e-8;
fitOptions.nzTol            = 1e-5;
fitOptions.lambda1          = 0;
fitOptions.c                = 0.01;   % must match cleanOpts.floor
fitOptions.rho              = 50;
fitOptions.delaySteps       = 1;      % 10 ms at the 100 Hz LASSO grid
fitOptions.excitationThreshold = 0.01;
fitOptions.robustInitIter   = 2;
fitOptions.robustIter       = 2;
fitOptions.huberDeltaFactor = 1.345;
fitOptions.source           = 'MocoInverse';
fitOptions.groupLabels      = {'stance', 'swing'};
fitOptions.groupPhases      = {[0 1], [2 3 4]};
fitOptions.lambdaPathConfig = struct( ...
    'nLambda', 60, ...
    'lambdaMinRatio', 1e-4, ...
    'tolSelect', 0.05, ...
    'selectionMetric', 'post_refit_train_censored_rmse');
fitOptions.verbose          = false;
if strcmp(variant, 'kneerule')
    fitOptions.lambdaPathConfig = struct( ...
        'nLambda', 60, ...
        'lambdaMinRatio', 1e-4, ...
        'selectionMode', 'knee', ...
        'minSupport', 1, ...
        'selectionMetric', 'post_refit_train_censored_rmse');
end
if isfield(opts, 'fitOptions')
    f = opts.fitOptions;
    for k = fieldnames(f)'
        fitOptions.(k{1}) = f.(k{1});
    end
end

%% ---- ensemble settings ------------------------------------------------
options = struct();
options.nSeeds             = 20;
options.baseSeed           = 2026;
options.resampleMode       = 'run_bootstrap';
options.subsampleFraction  = 0.8;
options.maxBlockLen        = 0;
options.consensusRule      = 'majority';
options.piThreshold        = 0.7;
options.tieBreak           = 'include';
options.stableOnPi         = 0.9;
options.stableOffPi        = 0.1;
options.clusterJaccard     = 0.9;
options.conformJaccard     = 0.8;
options.minStabilityJaccard = 0.35;
options.maxRMSEIncrease     = 0.15;
options.computeReferenceFit = true;
options.useParallel        = true;
options.workerThreads      = 1;
options.nRetry             = 3;
options.saveResults        = true;
options.resumeFromCheckpoint = false;
options.verbose            = true;
if strcmp(variant, 'kneerule')
    options.consensusRule = 'stability';
    options.piThreshold   = 0.7;
end
if isfield(opts, 'ensemble')
    e = opts.ensemble;
    for k = fieldnames(e)'
        options.(k{1}) = e.(k{1});
    end
end
if isfield(opts, 'resumeFromCheckpoint')
    options.resumeFromCheckpoint = opts.resumeFromCheckpoint;
end
options.outFile        = outMat;
options.diagFile       = diagMat;
options.checkpointFile = ckptMat;
options.fitOptions     = fitOptions;
options.trialDir       = p.trialDir;   % for ensure_init_state_path

makeFitPlots = true;
if isfield(opts, 'makeFitPlots'), makeFitPlots = opts.makeFitPlots; end
%% =======================================================================

if ~isfile(datasetSto)
    error('DatasetNotFound', ...
        'LASSO dataset not found:\n  %s\nRun build_lasso_dataset first.', datasetSto);
end
if ~isfile(datasetMat)
    error('DatasetMatNotFound', ...
        'Dataset .mat not found:\n  %s\nRun build_lasso_dataset first.', datasetMat);
end

S = load(datasetMat, 'ds');
ds = S.ds;
fitOptions.sampleWeight  = ds.sampleWeight(:);
fitOptions.preprocessing = ds.meta;
options.fitOptions       = fitOptions;

fprintf('[input] dataset   : %s\n', datasetSto);
fprintf('[input] time      : %.3f .. %.3f s (%d samples, %.1f Hz)\n', ...
    ds.time(1), ds.time(end), numel(ds.time), 1 / median(diff(ds.time)));
fprintf('[input] valid     : %d / %d samples (%.1f %%)\n', ...
    nnz(ds.validMask), numel(ds.validMask), 100 * mean(ds.validMask));
fprintf('[config] seeds    : %d (baseSeed=%d)\n', options.nSeeds, options.baseSeed);
fprintf('[config] consensus: %s (tie=%s)\n', options.consensusRule, options.tieBreak);

%% ---- run ---------------------------------------------------------------
t0 = tic;
[R, D] = lasso_stability_identification(datasetSto, options); %#ok<NASGU>
elapsed = toc(t0);

%% ---- report ------------------------------------------------------------
lasso = R.lasso;
C = R.consensus;
muscleNames = lasso.muscleNames;

fprintf('\n===== FROZEN 0-1 STRUCTURE (consensus) =====\n');
fprintf('  %-4s %-10s %6s %6s %8s %8s\n', 'grp', 'label', 'nnz', 'of', 'median', 'pi>=.9');
for g = 1:numel(C.mask)
    fprintf('  %-4d %-10s %6d %6d %8g %8d\n', g, ...
        lasso.identification.groupLabels{g}, nnz(C.mask{g}), C.nElem, ...
        median(C.supportSizes{g}), C.nStableOn(g));
end
fprintf('\n  %-12s %8s %8s %8s\n', 'muscle', 'stance', 'swing', 'total');
totalNnz = 0;
for m = 1:numel(muscleNames)
    n1 = nnz(C.mask{1}(:, m));
    n2 = nnz(C.mask{2}(:, m));
    totalNnz = totalNnz + n1 + n2;
    fprintf('  %-12s %8d %8d %8d\n', muscleNames{m}, n1, n2, n1 + n2);
end
fprintf('  %-12s %8d %8d %8d\n', '(total)', ...
    nnz(C.mask{1}), nnz(C.mask{2}), totalNnz);
fprintf('\n  CMA-ES vector length = %d  (nnz_stance + 9 + nnz_swing + 9)\n', ...
    R.totalLen);
fprintf('  elapsed = %.1f s (%.1f min)\n', elapsed, elapsed / 60);

%% ---- verify the emitted controller loads -------------------------------
try
    [initPara, reflexParamMap, reflexTemplate] = ...
        load_lasso_reflex_controller(outMat); %#ok<NASGU>
    fprintf('\n[check] load_lasso_reflex_controller OK: totalLen=%d, %d groups, %d phases\n', ...
        reflexParamMap.totalLen, numel(reflexParamMap.groups), reflexTemplate.nPhases);
    assert(reflexParamMap.totalLen == R.totalLen, ...
        'Total parameter count mismatch: loader %d vs expected %d.', ...
        reflexParamMap.totalLen, R.totalLen);
    fprintf('[check] totalLen matches the consensus structure.\n');
catch ME
    warning('Stability:LoaderCheckFailed', ...
        'Emitted controller did not load as expected: %s', ME.message);
end

%% ---- plots -------------------------------------------------------------
if makeFitPlots
    plot_lasso_stability_report(R, p.lassoOut);
    fprintf('[save] figures: %s\\lasso_stability_*.png\n', p.lassoOut);
end

fprintf('\nDone.\n');
fprintf('Next: demo with motionData = ''%s''.\n', outMat);
fprintf('      The 0-1 map is frozen; CMA-ES only tunes the values inside it.\n');
fprintf('=====================================================================\n');
diary off;
end