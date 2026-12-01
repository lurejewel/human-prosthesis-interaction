function lasso = identify_lasso_controller(trialDir, opts)
%IDENTIFY_LASSO_CONTROLLER  Fit the stance/swing adaptive LASSO reflex
%   controller for one trial (function form of the former
%   Adaptive_LASSO_MocoInverse.m script).
%
%   lasso = identify_lasso_controller(trialDir)
%   lasso = identify_lasso_controller(trialDir, opts)
%
% Inputs (resolved by trial_paths.m, experiment name = basename(trialDir)):
%   <trial>/lasso/moco_lasso_dataset.sto/.mat  (from build_lasso_dataset)
%
% Outputs (all inside <trial>/lasso/):
%   lasso_controller.mat        grouped-v2 controller; loadable by
%                               load_lasso_reflex_controller.m; carries
%                               lasso.initStatePath
%   <TRIAL>_init_state.sto      first frame of the analysis window packed
%                               for prepare_fresh_start (write_init_state_sto)
%   lasso_fit_diagnostics.mat   coefficients, predictions, lambda paths, RMSE
%   lasso_sparsity_knee.png     per-muscle/phase Pareto paths + selection
%   identify_lasso_controller.log
%
% opts (optional):
%   makeFitPlots   default true
%   fitOptions     struct overriding any fitting option below (gamma, c,
%                  rho, delaySteps, robustIter, lambdaPathConfig, ...)
%   solutionFile/grfFile/...   forwarded to trial_paths (rarely needed)
%
% See also build_lasso_dataset, trial_paths, run_lasso_pipeline,
%          identify_lasso_stability.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));
p = trial_paths(trialDir, opts);

datasetDir = p.lassoOut;
datasetSto = fullfile(datasetDir, 'moco_lasso_dataset.sto');
datasetMat = fullfile(datasetDir, 'moco_lasso_dataset.mat');
outMat      = fullfile(datasetDir, 'lasso_controller.mat');
diagMat     = fullfile(datasetDir, 'lasso_fit_diagnostics.mat');
kneeFigFile = fullfile(datasetDir, 'lasso_sparsity_knee.png');

logFilePath = fullfile(datasetDir, 'identify_lasso_controller.log');
if isfile(logFilePath)
    delete(logFilePath);
end
diary(logFilePath);
diary on;
logCleanup = onCleanup(@() diary('off'));

fprintf('=====================================================================\n');
fprintf(' Adaptive LASSO for MocoInverse-derived excitations\n');
fprintf(' trial   : %s\n', p.name);
fprintf(' started : %s\n', char(datetime));
fprintf('=====================================================================\n');

%% ======================= fitting options =================================
% 拟合策略参数；数据清洗参数在 build_lasso_dataset 的 cleanOpts 里。
%   c = 0.01               censoring floor，必须与 cleanOpts.floor 一致；
%   rho = 50               censored hinge 强度；
%   delaySteps = 1          100 Hz 网格下 10 ms 反射延迟；
%   robustIter = 2         选定 support 后的 Huber IRLS 次数；
%   huberDeltaFactor=1.345 经典 Huber 常数。
options = struct();
options.gamma            = 1;
options.epsilonOLS       = 1e-8;
options.nzTol            = 1e-5;
options.lambda1          = 0;
options.c                = 0.01;   % must match cleanOpts.floor
options.rho              = 50;
options.delaySteps       = 1;      % 10 ms at the 100 Hz LASSO grid
options.excitationThreshold = 0.01;
options.robustInitIter   = 2;
options.robustIter       = 2;
options.huberDeltaFactor = 1.345;
options.source           = 'MocoInverse';
options.groupLabels      = {'stance', 'swing'};
options.groupPhases      = {[0 1], [2 3 4]};
options.lambdaPathConfig = struct( ...
    'nLambda', 60, ...
    'lambdaMinRatio', 1e-4, ...
    'selectionMode', 'knee', ...
    'minSupport', 1, ...
    'selectionMetric', 'post_refit_train_censored_rmse');
if isfield(opts, 'fitOptions')
    f = opts.fitOptions;
    for k = fieldnames(f)'
        options.(k{1}) = f.(k{1});
    end
end

makeFitPlots = true;
if isfield(opts, 'makeFitPlots'), makeFitPlots = opts.makeFitPlots; end
%% =======================================================================

if ~isfile(datasetSto)
    error('DatasetNotFound', ...
        ['LASSO dataset not found:\n  %s\n' ...
         'Run build_lasso_dataset(''%s'') first.'], datasetSto, p.trialDir);
end
if ~isfile(datasetMat)
    error('DatasetMatNotFound', ...
        ['Dataset .mat not found:\n  %s\n' ...
         'Run build_lasso_dataset(''%s'') first.'], datasetMat, p.trialDir);
end

S = load(datasetMat, 'ds');
ds = S.ds;

nMuscles = numel(ds.muscleNames);
assert(mod(nMuscles, 2) == 0, 'Expected right/left muscle pairs.');
nMusclesPerSide = nMuscles / 2;
nFeatures = 2 * nMusclesPerSide + 8;
Q = 2 * ones(nFeatures, nMusclesPerSide);
jointsFirst = 2 * nMusclesPerSide + 1;
for m = 1:nMusclesPerSide
    Q([m, m + nMusclesPerSide], m) = 1;
    Q(jointsFirst:end, m) = 10;
end
muscleNames = ds.muscleNames(1:nMusclesPerSide);
hipMuscles = find(ismember(muscleNames, ...
    {'hamstrings_r', 'glut_max_r', 'iliopsoas_r', 'rect_fem_r'}));
kneeMuscles = find(ismember(muscleNames, ...
    {'hamstrings_r', 'bifemsh_r', 'rect_fem_r', 'vasti_r', 'gastroc_r'}));
ankleMuscles = find(ismember(muscleNames, {'gastroc_r', 'soleus_r', 'tib_ant_r'}));
assert(numel(hipMuscles) == 4 && numel(kneeMuscles) == 5 && ...
    numel(ankleMuscles) == 3, 'Muscle names do not match the anatomical prior.');
Q(jointsFirst+(0:3), hipMuscles) = 2;   % pelvis and hip
Q(jointsFirst+(4:5), kneeMuscles) = 2;  % knee
Q(jointsFirst+(6:7), ankleMuscles) = 2; % ankle
options.penaltyMatrix = Q;

options.sampleWeight = ds.sampleWeight(:);
options.preprocessing = ds.meta;

fprintf('[input] dataset : %s\n', datasetSto);
fprintf('[input] time    : %.3f .. %.3f s (%d samples, %.1f Hz)\n', ...
    ds.time(1), ds.time(end), numel(ds.time), 1 / median(diff(ds.time)));
fprintf('[input] target  : %s\n', ds.qc.cleaning.targetSource);
fprintf('[input] valid   : %d / %d samples (%.1f %%)\n', ...
    nnz(ds.validMask), numel(ds.validMask), 100 * mean(ds.validMask));
fprintf('[input] model   : %s\n', ds.meta.modelFile);
fprintf('[prior] Q       : self length/force = 1; other allowed feedback = 2; non-associated joint = 10\n');

%% ---- fit ---------------------------------------------------------------
[fit, lasso] = fit_adaptive_lasso_phase_model(datasetSto, options);

%% ---- save --------------------------------------------------------------
lasso.source        = 'MocoInverse';
lasso.datasetFile   = datasetSto;
lasso.created       = char(datetime);
lasso.preprocessing = ds.meta;
lasso.qc            = ds.qc;

% ---- pack the per-experiment initial state (first frame of this window) --
% prepare_fresh_start.m reads kinematics / joint moments from this file via
% lasso.initStatePath.  Always re-pack so the .sto matches the CURRENT ds.
initStatePath = fullfile(datasetDir, [p.name '_init_state.sto']);
write_init_state_sto(initStatePath, ds);
lasso.initStatePath = initStatePath;

save(outMat, 'lasso');
save(diagMat, 'fit', '-v7.3');

fprintf('\n[save] controller : %s\n', outMat);
fprintf('[save] diagnostics: %s\n', diagMat);

%% ---- fit-quality plots -------------------------------------------------
if makeFitPlots
    muscleNames = fit.muscleNames;
    t = ds.time;
    stanceMask = fit.phase.stanceMask;  % after delay mapping
    Y = fit.Y;
    nY = size(Y, 1);

    if numel(stanceMask) == numel(t)
        tFit = t;
    elseif numel(t) - options.delaySteps == nY
        tFit = t((options.delaySteps + 1):end);
    else
        tFit = linspace(t(1), t(end), nY).';
    end

    for m = 1:numel(muscleNames)
        figure('Name', sprintf('LASSO fit: %s', muscleNames{m}), ...
            'Color', 'w', 'Position', [80 80 1100 420]);
        hold on; grid on;
        shade_mask(tFit, stanceMask, [0.80 0.88 0.98]);
        plot(tFit, Y(:, m), 'k-', 'LineWidth', 1.4);
        plot(tFit, fit.YPred_adaptive(:, m), '-', 'Color', [0.20 0.45 0.75], ...
            'LineWidth', 1.0);
        plot(tFit, fit.YPred_refit(:, m), '-', 'Color', [0.85 0.33 0.10], ...
            'LineWidth', 1.2);
        xlim([tFit(1) tFit(end)]);
        ylim([0 1.05]);
        xlabel('t (s)'); ylabel('excitation');
        title(sprintf('%s  |  RMSE refit = %.4g  |  stance (blue) / swing (white)', ...
            muscleNames{m}, fit.RMSE_refit_full(m)), 'Interpreter', 'none');
        legend({'target (cleaned)', 'adaptive LASSO', 'robust refit'}, ...
            'Location', 'best');
    end

    figure('Name', 'LASSO fit summary', 'Color', 'w', ...
        'Position', [100 100 1000 360]);
    bar([fit.RMSE_adaptive_full, fit.RMSE_refit_full]);
    grid on;
    set(gca, 'XTick', 1:numel(muscleNames), 'XTickLabel', muscleNames, ...
        'XTickLabelRotation', 35);
    ylabel('weighted RMSE');
    legend({'adaptive LASSO', 'robust refit'}, 'Location', 'best');
    title('Per-muscle fit error (MocoInverse target)');
end

plot_full_data_knee(fit, kneeFigFile);
print_controller_parameters(lasso, fit);

fprintf('\n[knee-figure] %s\n', kneeFigFile);
fprintf('\nDone. Next: demo_predictiveForwardSimulation_humanModel with trialDir = ''%s''\n', p.trialDir);
fprintf('=====================================================================\n');
diary off;
end

%% ======================= local helpers ==================================
function shade_mask(t, mask, color)
mask = logical(mask(:));
if numel(mask) ~= numel(t)
    return;
end
d = diff([false; mask; false]);
starts = find(d == 1);
finish = find(d == -1) - 1;
yl = ylim();
for r = 1:numel(starts)
    a = starts(r); b = finish(r);
    if a >= 1 && b <= numel(t)
        patch([t(a), t(b), t(b), t(a)], ...
            [yl(1), yl(1), yl(2), yl(2)], color, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.45, 'HandleVisibility', 'off');
    end
end
end

function plot_full_data_knee(fit, figFile)
phaseNames = {'stance', 'swing'};
cols = {[0.90 0.55 0.10], [0.15 0.45 0.75]};
styles = {'-', '--'};
muscleNames = fit.muscleNames;
shortName = strrep(muscleNames, '_r', '');
abbr = {'HAM', 'BIF', 'GLU', 'ILI', 'REC', 'VAS', 'GAS', 'SOL', 'TA'};
nMus = numel(muscleNames);
kneeNnz = zeros(2, nMus);
xMax = 25;
yMax = 3;

for m = 1:nMus
    for g = 1:2
        path = fit.LambdaPath.(phaseNames{g}){m};
        x = path.supportSize(:);
        y = path.trainErrorRefit(:) / max(path.minTrainErrorRefit, eps);
        ok = isfinite(x) & isfinite(y) & x >= path.minSupport;
        xMax = max(xMax, max(x(ok)) + 2);
        yMax = max(yMax, 1.05 * max(y(ok)));
        kneeNnz(g, m) = path.supportSize(path.selectedIdx);
    end
end

fig = figure('Name', 'Full-data LASSO knee selection', 'Color', 'w', ...
    'Position', [30 30 1500 1480]);
tl = tiledlayout(4, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:nMus
    nexttile(m); hold on; grid on;
    for g = 1:2
        path = fit.LambdaPath.(phaseNames{g}){m};
        x = path.supportSize(:);
        y = path.trainErrorRefit(:) / max(path.minTrainErrorRefit, eps);
        ok = isfinite(x) & isfinite(y) & x >= path.minSupport;
        x = x(ok); y = y(ok);
        if numel(x) < 2
            continue;
        end
        [xf, yf] = pareto_front(x, y);
        plot(xf, yf, styles{g}, 'Color', cols{g}, 'LineWidth', 1.6);
        scatter(x, y, 24, cols{g}, 'filled', 'MarkerFaceAlpha', 0.55, ...
            'MarkerEdgeColor', 'none', 'HandleVisibility', 'off');
        k = path.selectedIdx;
        plot(path.supportSize(k), path.trainErrorRefit(k) / ...
            max(path.minTrainErrorRefit, eps), 'p', 'MarkerSize', 11, ...
            'MarkerFaceColor', cols{g}, 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
    end
    xlim([0 xMax]); ylim([0.98 yMax]);
    title(sprintf('%s   (knee S%d/W%d)', shortName{m}, ...
        kneeNnz(1, m), kneeNnz(2, m)), 'FontSize', 9, 'Interpreter', 'none');
    if m > 6
        xlabel('support size (nonzeros)');
    end
    if mod(m - 1, 3) == 0
        ylabel('RMSE / best');
    end
end

nexttile(10);
bar(kneeNnz.', 'grouped'); grid on;
set(gca, 'XTick', 1:nMus, 'XTickLabel', abbr, 'XTickLabelRotation', 35);
ylabel('nonzeros'); title('Selected support per muscle', 'FontSize', 9);
legend(phaseNames, 'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 7);

nexttile(11);
bar(fit.RMSE_refit_full(:)); grid on;
set(gca, 'XTick', 1:nMus, 'XTickLabel', abbr, 'XTickLabelRotation', 35);
ylabel('weighted RMSE'); title('Final full-data refit', 'FontSize', 9);

nexttile(12); axis off; hold on;
hS = plot(nan, nan, '-o', 'Color', cols{1}, 'LineWidth', 1.6, 'MarkerSize', 3);
hW = plot(nan, nan, '--o', 'Color', cols{2}, 'LineWidth', 1.6, 'MarkerSize', 3);
hK = plot(nan, nan, 'p', 'MarkerSize', 10, 'MarkerFaceColor', [0.6 0.6 0.6], ...
    'MarkerEdgeColor', 'k');
legend([hS hW hK], {'stance: dots = lambdas, solid = Pareto front', ...
    'swing: dots = lambdas, dashed = Pareto front', ...
    'selected knee (actual path index)'}, 'Location', 'northwest', 'FontSize', 7);
text(0.02, 0.48, sprintf(['knee support: stance %d + swing %d nonzeros\n' ...
    '=> %d parameters (incl. 18 biases)\nmean refit RMSE = %.5g'], ...
    sum(kneeNnz(1, :)), sum(kneeNnz(2, :)), sum(kneeNnz(:)) + 18, ...
    mean(fit.RMSE_refit_full)), 'Units', 'normalized', 'FontSize', 9, ...
    'VerticalAlignment', 'top');
title(tl, 'Full-data adaptive LASSO: per-muscle knee selection', 'FontSize', 11);

try
    exportgraphics(fig, figFile, 'Resolution', 150);
catch
    print(fig, figFile, '-dpng', '-r150');
end
end

function print_controller_parameters(lasso, fit)
bounds = lasso.parameterBounds;
boundTol = 1e-6 * max(1, max(abs(bounds)));
fprintf('\n========== IDENTIFIED CONTROLLER PARAMETERS ==========\n');
fprintf('Every selected-mask gain and every bias is printed.\n');
nGain = 0;
nAtBound = 0;
for g = 1:numel(lasso.groups)
    grp = lasso.groups(g);
    fprintf('\n[%s | gait phase(s): %s]\n', grp.label, ...
        strjoin(string(grp.phases), ', '));
    for m = 1:numel(lasso.muscleNames)
        muscle = lasso.muscleNames{m};
        bias = grp.bias(m);
        nAtBound = nAtBound + any(abs(bias - bounds) < boundTol);
        fprintf('  %s (bias = %+.8g):\n', muscle, bias);
        selected = find(grp.mask(:, m));
        if isempty(selected)
            fprintf('    No selected feature feedback (bias only).\n');
        end
        for f = selected'
            gain = grp.beta(f, m);
            nGain = nGain + 1;
            atBound = any(abs(gain - bounds) < boundTol);
            nAtBound = nAtBound + atBound;
            boundTag = '';
            if atBound
                boundTag = ' [at bound]';
            end
            fprintf('    %-36s -> %-14s : gain = %+.8g%s\n', ...
                fit.featureNames{f}, muscle, gain, boundTag);
        end
    end
end
fprintf('\nTotal selected gains: %d; biases: %d; free parameters: %d\n', ...
    nGain, 2 * numel(lasso.muscleNames), nGain + 2 * numel(lasso.muscleNames));
fprintf('Parameters within %.3g of a bound: %d\n', boundTol, nAtBound);
fprintf('Mean full-data refit RMSE: %.6g\n', mean(fit.RMSE_refit_full));
fprintf('=======================================================\n');
end

function [xf, yf] = pareto_front(x, y)
x = x(:); y = y(:);
nd = true(numel(x), 1);
for i = 1:numel(x)
    for j = 1:numel(x)
        if j ~= i && x(j) <= x(i) && y(j) <= y(i) && ...
                (x(j) < x(i) || y(j) < y(i))
            nd(i) = false;
            break;
        end
    end
end
xf = x(nd); yf = y(nd);
[xf, order] = sort(xf);
yf = yf(order);
end