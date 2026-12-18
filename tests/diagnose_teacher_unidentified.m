function diagnose_teacher_unidentified(opts)
%DIAGNOSE_TEACHER_UNIDENTIFIED  为什么 teacher 辨识有那么多真值特征未辨识。
%
%   区分两种可能：
%     (a) 该特征从未出现在 lambda 路径的任何支撑上  -> 路径/门控问题
%         （自适应权重 W = 1/max(|beta_OLS|,eps)^gamma、解剖先验 Q、lambda 网格范围）
%     (b) 出现过但 knee 没选它                      -> 选择准则问题
%
%   同时统计每格路径实际经过多少个"不同支撑"：给定支撑后重拟合是确定性的，
%   所以同一支撑的所有 lambda 给出完全相同的 RMSE，路径上 60 个 lambda 只会
%   塌成寥寥几个可见位置。knee 只能在这几个候选里选。
%
%   全部用 <outDir>/lasso_fit_diagnostics.mat 与 ground_truth_comparison.mat，
%   不需要重新拟合。
%
%   opts: outDir（默认 tests/teacher_recovery_UN）

if nargin < 1 || isempty(opts), opts = struct(); end
thisDir = fileparts(mfilename('fullpath'));
if ~isfield(opts, 'outDir'), opts.outDir = fullfile(thisDir, 'teacher_recovery_UN'); end

S = load(fullfile(opts.outDir, 'lasso_fit_diagnostics.mat'), 'fit');
fit = S.fit;
G = load(fullfile(opts.outDir, 'ground_truth_comparison.mat'), 'res');
cmp = G.res.compare;
phaseNames = {'stance', 'swing'};
nMus = numel(fit.muscleNames);

fprintf('=== 路径实际经过的"不同支撑"数（knee 的候选集大小）===\n');
fprintf('%-12s %-7s %6s %8s  %s\n', 'muscle', 'phase', 'nOK', 'nUniq', '各支撑: 特征索引(RMSE 区间, lambda 数)');
pathInfo = struct();
for g = 1:2
    for m = 1:nMus
        path = fit.LambdaPath.(phaseNames{g}){m};
        if ~isfield(path, 'supportPath') || numel(path.supportPath) < 2
            fprintf('%-12s %-7s  (退化路径)\n', fit.muscleNames{m}, phaseNames{g});
            continue;
        end
        sizes = path.supportSize(:);
        ok = isfinite(path.trainErrorRefit(:)) & sizes >= path.minSupport;
        nOK = nnz(ok);
        keys = cell(numel(path.supportPath), 1);
        for k = 1:numel(path.supportPath)
            keys{k} = mat2str(sort(path.supportPath{k}(:))');
        end
        [uk, ~, ic] = unique(keys(ok));
        nUniq = numel(uk);
        pathInfo.(phaseNames{g}){m} = struct('nOK', nOK, 'nUniq', nUniq, ...
            'keys', {uk}, 'ic', ic, 'ok', ok);
        desc = '';
        idx = find(ok);
        for u = 1:nUniq
            sel = idx(ic == u);
            rr = path.trainErrorRefit(sel);
            desc = [desc, sprintf(' [%s](%.3g~%.3g, n=%d)', uk{u}, min(rr), max(rr), numel(sel))]; %#ok<AGROW>
        end
        fprintf('%-12s %-7s %6d %8d %s\n', fit.muscleNames{m}, phaseNames{g}, nOK, nUniq, desc);
    end
end

fprintf('\n=== 未辨识 (FN) 特征：是否曾出现在路径上 ===\n');
fprintf('%-12s %-7s %-28s %11s %11s %6s %9s %9s\n', ...
    'muscle', 'phase', 'feature', 'beta_OLS', 'W', 'Q', '路径出现', '选中');
Q = fit.penaltyMatrix;
if iscell(Q), Q = Q{1}; end
nNever = 0; nOnPath = 0; nFN = 0;
for g = 1:2
    ph = phaseNames{g};
    fn = cmp.(ph).FN;
    if ~isfield(pathInfo, ph), continue; end
    for m = 1:nMus
        rows = find(fn(:, m));
        if isempty(rows), continue; end
        path = fit.LambdaPath.(ph){m};
        validPt = path.supportSize(:) >= path.minSupport;
        bOLS = fit.beta_OLS.(ph)(rows, m);
        W    = fit.W.(ph)(rows, m);
        for ii = 1:numel(rows)
            r = rows(ii);
            seen = false;
            for k = 1:numel(path.supportPath)
                if validPt(k) && any(path.supportPath{k}(:) == r)
                    seen = true; break;
                end
            end
            nFN = nFN + 1;
            if seen, nOnPath = nOnPath + 1; else, nNever = nNever + 1; end
            fprintf('%-12s %-7s %-28s %11.4g %11.4g %6.2f %9s %9.0f\n', ...
                fit.muscleNames{m}, ph, fit.featureNames{r}, bOLS(ii), W(ii), ...
                Q(r, m), merge_if(seen, 'YES', 'never'), 0);
        end
    end
end
fprintf('\nFN 共 %d 项：从未出现在路径上 %d，曾出现但未被 knee 选中 %d\n', ...
    nFN, nNever, nOnPath);

fprintf('\n=== 已辨识 (TP) 特征对照 ===\n');
fprintf('%-12s %-7s %-28s %11s %11s %6s\n', 'muscle', 'phase', 'feature', 'beta_OLS', 'W', 'Q');
for g = 1:2
    ph = phaseNames{g};
    tp = cmp.(ph).TP;
    for m = 1:nMus
        rows = find(tp(:, m));
        for ii = 1:numel(rows)
            r = rows(ii);
            fprintf('%-12s %-7s %-28s %11.4g %11.4g %6.2f\n', ...
                fit.muscleNames{m}, ph, fit.featureNames{r}, ...
                fit.beta_OLS.(ph)(r, m), fit.W.(ph)(r, m), Q(r, m));
        end
    end
end

fprintf('\n=== lambda 网格 ===\n');
lpc = fit.lambdaPathConfig;
fprintf('nLambda=%d, lambdaMinRatio=%g, selectionMode=%s, minSupport=%d\n', ...
    lpc.nLambda, lpc.lambdaMinRatio, lpc.selectionMode, lpc.minSupport);
fprintf('gamma=%g, epsilonOLS=%g, lambda1=%g (lambda1=0 即无 group 惩罚)\n', ...
    fit.options.gamma, fit.options.epsilonOLS, fit.options.lambda1);
for g = 1:2
    for m = 1:nMus
        path = fit.LambdaPath.(phaseNames{g}){m};
        if ~isfield(path, 'lambda2Max') || ~isfinite(path.lambda2Max), continue; end
        fprintf('  %-12s %-7s lambda2Max=%.4g  路径支撑范围 S=%d..%d\n', ...
            fit.muscleNames{m}, phaseNames{g}, path.lambda2Max, ...
            min(path.supportSize(path.supportSize > 0)), max(path.supportSize));
    end
end
end

function s = merge_if(c, a, b)
if c, s = a; else, s = b; end
end