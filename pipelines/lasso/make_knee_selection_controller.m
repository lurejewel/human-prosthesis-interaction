function A = make_knee_selection_controller(trialDir, opts)
%MAKE_KNEE_SELECTION_CONTROLLER  Build the controller that uses each
%   muscle-group's own lambda-path knee instead of a tolSelect rule.
%
%   A = make_knee_selection_controller(trialDir)
%   A = make_knee_selection_controller(trialDir, opts)
%
%   For every (muscle, phase group) this takes the Kneedle knee of its own
%   (support size, RMSE/best RMSE) path -- computed on the Pareto-filtered
%   points -- and uses the support at that path index as the structure.  The
%   coefficients are then re-estimated on the FULL data with that frozen mask
%   (mask_override), exactly like the consensus controllers.
%
%   This is an ALTERNATIVE selection rule to `tolSelect`; it is provided for
%   comparison / inspection, not as the default pipeline.
%
%   Requires the stability diagnostics of the trial (from
%   identify_lasso_stability).  Inputs/outputs resolve via trial_paths.m;
%   experiment name = basename(trialDir).
%
%   Outputs (inside <trial>/lasso/)
%   -------
%   lasso_controller_knee.mat              (the controller)
%   lasso_fit_quality_knee.png             (30 s traces)
%   lasso_fit_quality_zoom_knee.png        (3 s traces)
%   lasso_fit_rmse_comparison_knee.png     (RMSE bars)
%   A  : summary struct (mask, total parameters, per-muscle RMSE, knee nnz)
%
%   opts: diagFile (stability diagnostics .mat), outFile (controller path).
%
%   See also plot_lasso_fit_quality, plot_lasso_sparsity_tradeoff.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));
p = trial_paths(trialDir);
stoFile = fullfile(p.lassoOut, 'moco_lasso_dataset.sto');
outDir = p.lassoOut;
diagFile = fullfile(p.lassoOut, 'lasso_stability_diagnostics.mat');
if isfield(opts, 'diagFile'), diagFile = opts.diagFile; end

S = load(diagFile, 'R');
R = S.R;
ref = R.fitReference;
phs = ref.options.groupLabels(:)';
nG = numel(phs);
nMus = numel(ref.muscleNames);
p = size(ref.X, 2);
if isfield(ref.options, 'muscleGroupAssign') && ~isempty(ref.options.muscleGroupAssign)
    groupAssign = logical(ref.options.muscleGroupAssign);
else
    groupAssign = true(nMus, nG);
end

mask = cell(1, nG);
kneeNnz = zeros(nG, nMus);
for g = 1:nG
    ph = phs{g};
    mask{g} = false(p, nMus);
    for m = 1:nMus
        if ~groupAssign(m, g)
            continue;   % this muscle does not use this group
        end
        path = ref.LambdaPath.(ph){m};
        x = path.supportSize(:);
        y = path.trainErrorRefit(:) / max(path.minTrainErrorRefit, eps);
        k = knee_index(x, y);
        mask{g}(path.supportPath{k}, m) = true;
        kneeNnz(g, m) = numel(path.supportPath{k});
    end
end

o = ref.options;
o.maskOverride = mask;
o.verbose = false;
o.storeLambdaPath = false;
D = load_lasso_design_matrices(stoFile, o);
[fitK, lassoK] = fit_adaptive_lasso_core(D, o);

totalLen = 0;
for g = 1:nG
    totalLen = totalLen + nnz(mask{g}) + nnz(groupAssign(:, g));
end

% ---- save the controller -------------------------------------------------
lasso = lassoK; %#ok<NASGU>
% per-experiment initial state for prepare_fresh_start (pack if absent)
lasso.initStatePath = ensure_init_state_path(trialDir);
ctrlFile = fullfile(outDir, 'lasso_controller_knee.mat');
if isfield(opts, 'outFile'), ctrlFile = opts.outFile; end
save(ctrlFile, 'lasso');

% ---- diagnostics struct for the plotting function ------------------------
Rk = struct();
Rk.fitFinal = fitK;
Rk.totalLen = totalLen;
Rk.fitReference = ref;
Rk.referenceTotalLen = R.referenceTotalLen;
Rk.mask = mask;
Rk.kneeNnz = kneeNnz;
R = Rk; %#ok<NASGU>
diagFile = fullfile(outDir, '_knee_diag.mat');
save(diagFile, 'R');

% ---- figures (same layout as the consensus fit-quality figures) ----------
dsMat = fullfile(p.lassoOut, 'moco_lasso_dataset.mat');
plot_lasso_fit_quality(diagFile, dsMat, outDir, [], '_knee');

A = struct();
A.controllerFile = ctrlFile;
A.diagFile = diagFile;
A.totalLen = totalLen;
A.kneeNnz = kneeNnz;
A.meanRMSE = mean(fitK.RMSE_refit_full);
A.perMuscleRMSE = fitK.RMSE_refit_full(:).';
A.refMeanRMSE = mean(ref.RMSE_refit_full);

fprintf('\n[knee] %s | total params=%d (ref %d)\n', ...
    strjoin(arrayfun(@(g) sprintf('%s nnz=%d', phs{g}, nnz(mask{g})), 1:nG, ...
    'UniformOutput', false), ', '), totalLen, Rk.referenceTotalLen);
fprintf('[knee] mean RMSE = %.5f  (unfrozen reference %.5f, %+.1f%%)\n', ...
    A.meanRMSE, A.refMeanRMSE, 100 * (A.meanRMSE - A.refMeanRMSE) / A.refMeanRMSE);
fprintf('[knee] per-muscle RMSE = %s\n', mat2str(A.perMuscleRMSE, 4));
fprintf('[knee] wrote %s\n', ctrlFile);
end

%% ========================================================================
function k = knee_index(x, y)
%KNEE_INDEX  Kneedle knee on one muscle-group path; returns the PATH INDEX.
ok = isfinite(x) & isfinite(y) & x >= 1;   % exclude the zero-support solution
x = x(ok); y = y(ok);
ii = find(ok);
n = numel(x);
if n < 3
    k = ii(end);
    return;
end
% Pareto filter (minimise both), then sort by x
nd = true(n, 1);
for i = 1:n
    for j = 1:n
        if j ~= i && x(j) <= x(i) && y(j) <= y(i) && (x(j) < x(i) || y(j) < y(i))
            nd(i) = false;
            break;
        end
    end
end
x = x(nd); y = y(nd); ii = ii(nd);
[x, is] = sort(x); y = y(is); ii = ii(is);
xn = (x - min(x)) / max(max(x) - min(x), eps);
yn = (y - min(y)) / max(max(y) - min(y), eps);
d = (1 - xn) - yn;
[~, j] = max(d);
k = ii(j);
end
