function plot_teacher_identification(opts)
%PLOT_TEACHER_IDENTIFICATION  teacher (UN.sto) 辨识结果的两张诊断图。
%
%   plot_teacher_identification()
%   plot_teacher_identification(struct('outDir', 'tests/teacher_recovery_UN'))
%
%   图 1  knee 选择位置：每个 (肌肉, 相位) 的 lambda 路径（支撑大小 vs 相对
%         训练误差），Pareto 前沿 + 被选中的 knee 点。全截断格（如 vasti swing）
%         没有有效路径点，单独标注。
%   图 2  辨识参数对右侧 9 块肌肉 excitation 的拟合：目标 vs 预测，
%         底色标 stance / swing，标题给 RMSE。
%
%   数据来源：<outDir>/lasso_fit_diagnostics.mat（fit）与 UN.sto。
%   需要 MATLAB + OpenSim MATLAB API（load_lasso_design_matrices 读 .sto）。

if nargin < 1 || isempty(opts), opts = struct(); end
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fileparts(thisDir);
if ~isfield(opts, 'outDir'),  opts.outDir  = fullfile(thisDir, 'teacher_recovery_UN'); end
if ~isfield(opts, 'unSto'),   opts.unSto   = fullfile(repoRoot, 'tests', 'fixtures', 'UN.sto'); end
if ~isfield(opts, 'show'),    opts.show    = true; end

oldDir = cd(repoRoot);
restoreDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
addpath(fullfile(repoRoot, 'pipelines', 'lasso'));

diagFile = fullfile(opts.outDir, 'lasso_fit_diagnostics.mat');
if ~isfile(diagFile)
    error('plot_teacher_identification:noDiagnostics', '缺少 %s', diagFile);
end
S = load(diagFile, 'fit');
fit = S.fit;
phaseNames = {'stance', 'swing'};
nMus = numel(fit.muscleNames);

%% ======================================================================
%  图 1：knee 选择位置
% ======================================================================
f1 = figure('Name', 'teacher knee selection', 'Color', 'w', ...
    'Position', [20 20 1900 1000]);
tl1 = tiledlayout(3, 6, 'TileSpacing', 'compact', 'Padding', 'compact');
cols = {[0.90 0.55 0.10], [0.15 0.45 0.75]};   % stance / swing
nFullyCensored = 0;

for m = 1:nMus
    for g = 1:2
        ax = nexttile; hold(ax, 'on'); grid(ax, 'on');
        path = fit.LambdaPath.(phaseNames{g}){m};
        shortName = strrep(fit.muscleNames{m}, '_r', '');
        if numel(path.supportSize) < 2 || any(~isfinite(path.trainErrorRefit))
            % 全截断格：lambda 路径没有有效点，beta=0 / bias=c
            nFullyCensored = nFullyCensored + 1;
            text(ax, 0.5, 0.5, 'fully censored', ...
                'HorizontalAlignment', 'center', 'FontWeight', 'bold', ...
                'Color', [0.6 0.1 0.1], 'FontSize', 10);
            xlim(ax, [0 1]); ylim(ax, [0 1]);
            set(ax, 'XTick', [], 'YTick', []);
            title(ax, sprintf('%s | %s  (beta=0, bias=c)', shortName, phaseNames{g}), ...
                'FontSize', 9, 'Interpreter', 'none');
            continue;
        end
        % 纵轴用原始 refit RMSE，与 knee_index_path 实际使用的几何一致
        % （它对两轴做 min-max 归一化后取弦下方最大距离）。
        % 不再除以 minTrainErrorRefit：那只是正线性缩放，不改变膝点
        % （已验证 17 条路径 0 条差异），却会把量级放大到 10^4。
        x = path.supportSize(:);
        y = path.trainErrorRefit(:);
        ok = isfinite(x) & isfinite(y) & x >= path.minSupport;
        x = x(ok); y = y(ok);
        if numel(x) < 2
            title(ax, sprintf('%s | %s  (路径点不足)', shortName, phaseNames{g}), ...
                'FontSize', 9, 'Interpreter', 'none');
            continue;
        end
        [xf, yf] = pareto_front(x, y);
        plot(ax, xf, yf, '-', 'Color', cols{g}, 'LineWidth', 1.5);
        scatter(ax, x, y, 18, cols{g}, 'filled', 'MarkerFaceAlpha', 0.5);
        k = path.selectedIdx;
        plot(ax, path.supportSize(k), path.trainErrorRefit(k), 'p', ...
            'MarkerSize', 12, 'MarkerFaceColor', cols{g}, ...
            'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
        xlim(ax, [0 max(x) + 1]);
        ylim(ax, [0 max(y) * 1.08]);
        ylabel(ax, 'refit RMSE');
        title(ax, sprintf('%s | %s  knee S=%d, RMSE=%.3g', shortName, phaseNames{g}, ...
            path.supportSize(k), path.trainErrorRefit(k)), ...
            'FontSize', 9, 'Interpreter', 'none');
    end
end
title(tl1, sprintf('teacher knee selection  —  全截断格 %d 个（beta=0, bias=c）', ...
    nFullyCensored));
png1 = fullfile(opts.outDir, 'teacher_knee_selection.png');
save_fig(f1, png1);

%% ======================================================================
%  图 2：右侧 9 块肌肉的 excitation 拟合
% ======================================================================
D = load_lasso_design_matrices(opts.unSto, lasso_fit_default_options(struct('verbose', false)));
T = read_sto_mot_table(opts.unSto);
delay = D.delaySteps;
nRows = size(fit.Y, 1);
tTarget = T.time((1:nRows) + delay);      % Y 行 j 是原始帧 j+delay 的 excitation
stanceMask = D.phaseMask.stance(1:nRows);

f2 = figure('Name', 'teacher excitation fit', 'Color', 'w', ...
    'Position', [20 20 1700 1000]);
tl2 = tiledlayout(3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for m = 1:nMus
    ax = nexttile; hold(ax, 'on'); grid(ax, 'on');
    shade_mask(ax, tTarget, stanceMask, [0.86 0.92 0.99]);
    plot(ax, tTarget, fit.Y(:, m), 'k-', 'LineWidth', 1.3);
    pred = fit.YPred_refit(:, m);
    plot(ax, tTarget, pred, '-', 'Color', [0.85 0.33 0.10], 'LineWidth', 1.1);
    rm = sqrt(mean((fit.Y(:, m) - pred).^2, 'omitnan'));
    xlim(ax, [tTarget(1) tTarget(end)]);
    ylim(ax, [0 max(1e-3, 1.05 * max(fit.Y(:, m)))]);
    xlabel(ax, 't (s)'); ylabel(ax, 'excitation');
    title(ax, sprintf('%s   RMSE = %.4g', ...
        strrep(fit.muscleNames{m}, '_r', ''), rm), ...
        'FontSize', 10, 'Interpreter', 'none');
end
title(tl2, 'teacher：辨识参数对右侧肌肉 excitation 的拟合（蓝底 = stance）');
png2 = fullfile(opts.outDir, 'teacher_excitation_fit.png');
save_fig(f2, png2);

fprintf('knee 图    : %s\n', png1);
fprintf('excitation : %s\n', png2);
if opts.show
    figure(f1); figure(f2);
end
end

% ========================================================================
function save_fig(fig, png)
try
    exportgraphics(fig, png, 'Resolution', 150);
catch
    print(fig, png, '-dpng', '-r150');
end
end

function [xf, yf] = pareto_front(x, y)
x = x(:); y = y(:);
nd = true(numel(x), 1);
for i = 1:numel(x)
    for j = 1:numel(x)
        if j ~= i && x(j) <= x(i) && y(j) <= y(i) && (x(j) < x(i) || y(j) < y(i))
            nd(i) = false;
            break;
        end
    end
end
[xf, order] = sort(x(nd));
yf = y(nd);
yf = yf(order);
end

function shade_mask(ax, t, mask, color)
mask = logical(mask(:));
if numel(mask) ~= numel(t), return; end
d = diff([false; mask; false]);
starts = find(d == 1);
finish = find(d == -1) - 1;
yl = [0 1];
for r = 1:numel(starts)
    a = starts(r); b = finish(r);
    if a >= 1 && b <= numel(t)
        patch(ax, [t(a) t(b) t(b) t(a)], [yl(1) yl(1) yl(2) yl(2)], color, ...
            'EdgeColor', 'none', 'FaceAlpha', 0.45, 'HandleVisibility', 'off');
    end
end
end