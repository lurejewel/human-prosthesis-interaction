% =========================================================================
% Adaptive_LASSO_MocoInverse.m
%
% 作用
% ----
% 这是“MocoInverse 实测数据”分支的 LASSO main。它不修改旧的
% Adaptive_LASSO_StanceSwing.m（UN.sto 路径），而是读取接口生成的
% moco_lasso_dataset.sto/.mat，拟合 stance/swing 两组 adaptive LASSO，
% 输出一个新的控制器文件：
%
%     results/lasso_controller_result_moco.mat
%
% 输入
% ----
%   Sparse Group LASSO Validation/moco_dataset/moco_lasso_dataset.sto
%       —— 由 moco_inverse_to_lasso_dataset.m 生成；列名与 SCONE UN.sto 兼容。
%   Sparse Group LASSO Validation/moco_dataset/moco_lasso_dataset.mat
%       —— 提供 sampleWeight（排除 Moco 分段接缝/无效样本）、meta、QC。
%
% 输出
% ----
%   results/lasso_controller_result_moco.mat
%       lasso 结构，grouped v2 格式；可直接被 load_lasso_reflex_controller.m
%       读取，作为 demo 的 reflexParamMap/reflexTemplate/initPara 来源。
%   results/lasso_moco_fit_diagnostics.mat
%       fit 结构：系数、预测、lambda path、每块肌肉/相位的 RMSE、权重等。
%   results/lasso_sparsity_knee.png
%       每块肌肉/相位的 Pareto 路径、实际 selectedIdx 和参数汇总。
%   Adaptive_LASSO_MocoInverse.log
%       运行日志与全部选中 gain、bias、贴边数量的打印。
%
% 与旧 main 的差异
% ----------------
%   1. 数据集已经由接口清洗/相位标注，main 不再做滤波/相位判断；
%   2. 用 sampleWeight 排除接缝/坏样本，而不是删行——lambda path 依赖
%      时间连续性，删行会让样本索引和相位边界错位；
%   3. 选定 support 后的 post-selection refit 用 Huber IRLS，避免少数
%      excitation burst 主导系数；
%   4. 输出文件名带 _moco，避免覆盖旧的 UN.sto 控制器。
%
% 运行顺序
% --------
%   1) moco_inverse_to_lasso_dataset.m
%   2) Adaptive_LASSO_MocoInverse.m
%   3) 把 demo / prepare_fresh_start 的 lassoFile 指向
%      results/lasso_controller_result_moco.mat
% =========================================================================

close all; clear; clc;

scriptFullPath = mfilename('fullpath');
if isempty(scriptFullPath)
    scriptDir = pwd;
else
    scriptDir = fileparts(scriptFullPath);
end
addpath(scriptDir);
repoRoot = fileparts(scriptDir);
resultsDir = fullfile(repoRoot, 'results');
if ~exist(resultsDir, 'dir')
    mkdir(resultsDir);
end

logFilePath = fullfile(scriptDir, 'Adaptive_LASSO_MocoInverse.log');
if isfile(logFilePath)
    delete(logFilePath);
end
diary(logFilePath);
diary on;
logCleanup = onCleanup(@() diary('off'));

fprintf('=====================================================================\n');
fprintf(' Adaptive LASSO for MocoInverse-derived excitations\n');
fprintf(' started : %s\n', char(datetime));
fprintf('=====================================================================\n');

%% ======================= CONFIG ========================================
% 这里只放“拟合策略”参数；数据清洗参数已经在
% moco_inverse_to_lasso_dataset.m 的 cleanOpts 里，二者不要重复设置。
%
% 关键参数说明：
%   c = 0.01               censoring floor，必须与 cleanOpts.floor 一致；
%   rho = 50               censored hinge 强度；越大越强制
%                          X_C*beta+b <= c（不是 >= c）；
%   delaySteps = 1          100 Hz 网格下 10 ms 反射延迟；
%   robustIter = 2         选定 support 后的 Huber IRLS 次数；0 可做消融；
%   huberDeltaFactor=1.345 正态分布下 95% 效率的经典 Huber 常数；
%   lambdaPathConfig       nLambda/lambdaMinRatio/tolSelect 与旧 main 对齐。
datasetDir  = fullfile(scriptDir, 'moco_dataset');
datasetSto  = fullfile(datasetDir, 'moco_lasso_dataset.sto');
datasetMat  = fullfile(datasetDir, 'moco_lasso_dataset.mat');

outMat      = fullfile(resultsDir, 'lasso_controller_result_moco.mat');
diagMat     = fullfile(resultsDir, 'lasso_moco_fit_diagnostics.mat');
kneeFigFile = fullfile(resultsDir, 'lasso_sparsity_knee.png');

options = struct();
options.gamma            = 1;
options.epsilonOLS       = 1e-8;
options.nzTol            = 1e-5;
options.lambda1          = 0;
options.c                = 0.01;   % must match cleanOpts.floor
options.rho              = 50;
options.delaySteps       = 1;      % 10 ms at the 100 Hz LASSO grid
options.excitationThreshold = 0.01;
options.robustInitIter   = 2;      % Huber IRLS for initial adaptive-weight OLS
options.robustIter       = 2;      % Huber IRLS on selected support
options.huberDeltaFactor = 1.345;
options.source           = 'MocoInverse';
options.groupLabels      = {'stance', 'swing'};
options.groupPhases      = {[0 1], [2 3 4]};

options.lambdaPathConfig = struct( ...
    'nLambda', 60, ...
    'lambdaMinRatio', 1e-4, ...
    'selectionMode', 'knee', ... % 'tolSelect', 0.05, ...
    'minSupport', 1, ...
    'selectionMetric', 'post_refit_train_censored_rmse');

makeFitPlots = true;
%% =======================================================================

if ~isfile(datasetSto)
    error('DatasetNotFound', ...
        ['LASSO dataset not found:\n  %s\n' ...
         'Run moco_inverse_to_lasso_dataset.m first.'], datasetSto);
end
if ~isfile(datasetMat)
    error('DatasetMatNotFound', ...
        ['Dataset .mat not found:\n  %s\n' ...
         'Run moco_inverse_to_lasso_dataset.m first.'], datasetMat);
end

% sampleWeight 的长度是“接口时间网格”的长度（在 delay 之前）。
% fit_adaptive_lasso_phase_model 会在内部按 delaySteps 自动裁剪，和
% preprocessExcitationAndFeatures 的 target 对齐，所以这里直接传整列。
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
% 给 lasso 加来源/预处理/QC 字段，便于以后追溯“这个控制器是用哪版数据、
% 哪套清洗参数、哪个模型拟合的”。load_lasso_reflex_controller.m 会忽略
% 这些额外字段，不影响旧 loader。
lasso.source        = 'MocoInverse';
lasso.datasetFile   = datasetSto;
lasso.created       = char(datetime);
lasso.preprocessing = ds.meta;
lasso.qc            = ds.qc;

% ---- pack the per-experiment initial state (first frame of this window) --
% prepare_fresh_start.m reads kinematics / joint moments from this file via
% lasso.initStatePath instead of the old hard-coded UN.sto.  Always re-pack
% so the .sto matches the CURRENT dataset.
expName = 'moco_lasso_dataset';
if isfield(ds.meta, 'experimentName') && ~isempty(ds.meta.experimentName)
    expName = ds.meta.experimentName;
end
initStatePath = fullfile(datasetDir, [expName '_init_state.sto']);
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

    % fit.Y 已经按 delaySteps 去掉第一帧，而 ds.time 还是接口全长；
    % tFit 必须与 fit.Y 逐行对应，否则相位阴影/曲线会错位。
    %   * delaySteps=0：长度相同，直接用 t；
    %   * delaySteps>0 且长度差正好是 delaySteps：t(delay+1:end)；
    %   * 其他情况（理论上不该发生）：用 linspace 兜底，只用于画图。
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
fprintf('\nDone. Next: set lassoFile = ''%s'' in the predictive-simulation demo.\n', outMat);
fprintf('=====================================================================\n');
diary off;

%% ======================= local helpers ==================================
% 在时间轴上给 stance 区间画浅色背景。
% 只用于可视化，不参与拟合；mask 与 t 长度不一致时直接返回，避免画错。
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
