function res = test_teacher_ground_truth_recovery(opts)
%TEST_TEACHER_GROUND_TRUTH_RECOVERY  把生成 UN.sto 的 SCONE 控制器转成 20x9 矩阵
%   真值，并与 LASSO pipeline 在 UN.sto 上辨识出的 stance/swing 控制器逐项比对。
%
%   res = test_teacher_ground_truth_recovery()
%
%   真值来源（两者必须成对使用）
%   --------------------------------
%   H0918RS2v3.scone  提供结构：哪些 ConditionalController、每条反射的 target/source、
%                     延迟、以及固定不优化的 P0。
%   UN.par            提供优化后的增益实际值（.scone 里的 ~值<lo,hi> 只是初值+界，
%                     生成 UN.sto 用的是优化后的结果）。
%   UN.par 的参数名自带状态掩码与 target/source：
%     S11111 = 全部状态, S00011 = EarlyStance+LateStance, S11100 = Liftoff+Swing+Landing
%     S<mask>.<target>.<param>            单突触（source 默认 = target）
%     S<mask>.<target>-<source>.<param>   跨肌肉 / 跨 DOF
%
%   三个 ConditionalController 叠加（#1 覆盖全部状态）：
%     stance 真值 = #1 + #2      swing 真值 = #1 + #3
%   正好对应 LASSO 的 groupPhases = {[0 1],[2 3 4]}。
%
%   线性化的依据（SCONE 文档 ref:muscle_reflex / ref:dof_reflex）
%   --------------------------------------------------------
%   MuscleReflex: U = C0 + KF[(F-F0)]+ + KL[(L-L0)]+ + ...
%     allow_neg_F / allow_neg_L 默认 = 1 -> 不做 [.]+ 整流；F0 默认 0
%     KL 乘归一化纤维长度 L/Lopt，KF 乘归一化肌力 F/Fmax
%   DofReflex:   allow_neg_P / V / A 默认 = 1 -> 不整流
%     KP*(dof - P0) + KV*(dof_vel - V0)
%   该控制器未用 KV/KS/KA(肌肉) 项，也未设 C0/F0，故对 20 维特征完全线性。
%
%   特征行序（与 extract_lasso_reflex_features.m 一致）
%   -----------------------------------------------
%     1-9   同侧 9 肌肉 lCEN；10-18 同侧 9 肌肉 fATN；
%     19 pelvis_tilt, 20 pelvis_tilt_u（髋/膝/踝已不在特征集内）
%
%   需要 MATLAB + OpenSim MATLAB API。

if nargin < 1 || isempty(opts), opts = struct(); end
thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fileparts(thisDir);
outDir   = fullfile(thisDir, 'teacher_recovery_UN');
if ~isfield(opts, 'sconeFile'),     opts.sconeFile     = fullfile(outDir, 'H0918RS2v3.scone'); end
if ~isfield(opts, 'parFile'),       opts.parFile       = fullfile(outDir, 'UN.par');           end
if ~isfield(opts, 'unSto'),         opts.unSto         = fullfile(repoRoot, 'tests', 'fixtures', 'UN.sto'); end
if ~isfield(opts, 'controllerFile'), opts.controllerFile = fullfile(outDir, 'lasso_controller.mat'); end
if ~isfield(opts, 'clipLow'),       opts.clipLow       = 0.01; end

oldDir = cd(repoRoot);
restoreDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
addpath(fullfile(repoRoot, 'pipelines', 'lasso'));

fprintf('=== SCONE 真值 vs LASSO 辨识结果 ===\n');
fprintf('结构 .scone : %s\n', opts.sconeFile);
fprintf('增益 .par   : %s\n', opts.parFile);
fprintf('数据 UN.sto : %s\n', opts.unSto);
fprintf('辨识结果    : %s\n\n', opts.controllerFile);

muscleOrder = {'hamstrings','bifemsh','glut_max','iliopsoas','rect_fem', ...
               'vasti','gastroc','soleus','tib_ant'};

%% ---- 1. 解析 -----------------------------------------------------------
sc = parse_scone(opts.sconeFile);
pv = parse_par(opts.parFile);
res.scone = sc;
fprintf('[1] 解析：%d 个 ConditionalController，%d 条反射项；.par %d 个参数\n', ...
    numel(sc), sum(arrayfun(@(c) numel(c.reflexes), sc)), pv.Count);
for c = 1:numel(sc)
    fprintf('    #%d mask=S%s states=%s (%d 条)\n', c, ...
        state_mask(sc(c).states), sc(c).states, numel(sc(c).reflexes));
end

%% ---- 2. 20x9 真值矩阵 -------------------------------------------------
gt = build_ground_truth(sc, pv, muscleOrder);
res.gt = gt;
fprintf('\n[2] 真值矩阵（.par 优化值）\n');
fprintf('    stance: nnz(beta) = %d\n', nnz(gt.stance.beta));
fprintf('    swing : nnz(beta) = %d\n', nnz(gt.swing.beta));
fprintf('    支撑行: %s\n', mat2str(find(any(gt.stance.beta ~= 0, 2) | any(gt.swing.beta ~= 0, 2))'));

%% ---- 3. 自校验：用真值复现 UN.sto 的 excitation --------------------------
T = read_sto_mot_table(opts.unSto);
col = column_map(T.labels);
F = build_feature_matrix(T, col, muscleOrder);
stateR = T.data(:, col('leg1_r.state'));
target = T.data(:, cellfun(@(n) col([n '_r.excitation']), muscleOrder));

allDelay = all_reflex_delays(sc);
fprintf('\n[3] 自校验（与 UN.sto 记录的 excitation 比）\n');
fprintf('    .scone 延迟: %s s\n', mat2str(unique(allDelay)));
predTrue = predict_truth(sc, pv, F, T.time, stateR, muscleOrder, 'true', opts.clipLow);
predFlat = predict_truth(sc, pv, F, T.time, stateR, muscleOrder, 'flat', opts.clipLow);
rows = (1 + ceil(max(allDelay)/median(diff(T.time)))) : numel(T.time);
rTrue = sqrt(mean((predTrue(rows,:) - target(rows,:)).^2, 1));
rFlat = sqrt(mean((predFlat(rows,:) - target(rows,:)).^2, 1));
res.validation.rmseTrueDelay = rTrue;
res.validation.rmseFlatDelay = rFlat;
fprintf('    各自延迟   : mean RMSE = %.3e, max = %.3e\n', mean(rTrue), max(rTrue));
fprintf('    统一 10 ms : mean RMSE = %.3e, max = %.3e\n', mean(rFlat), max(rFlat));
if mean(rTrue) < 1e-3
    fprintf('    -> 转换正确，真值可用\n');
else
    fprintf('    !! 仍对不上，下面的权重比对需谨慎（支撑比对不受影响）\n');
end

%% ---- 4. 与辨识结果比对 --------------------------------------------------
C = load(opts.controllerFile, 'lasso');
lasso = C.lasso;
groups = {'stance', 'swing'};
for g = 1:2
    G = gt.(groups{g});
    identBeta = lasso.groups(g).beta;
    identMask = lasso.groups(g).mask;
    identBias = lasso.groups(g).bias(:)';

    gtSup = G.beta ~= 0;
    idSup = identMask;
    tp = gtSup & idSup; fp = ~gtSup & idSup; fn = gtSup & ~idSup;

    cmp = struct('nGT', nnz(gtSup), 'nIdent', nnz(idSup), ...
        'nTP', nnz(tp), 'nFP', nnz(fp), 'nFN', nnz(fn), ...
        'TP', tp, 'FP', fp, 'FN', fn, ...
        'gtBeta', G.beta, 'identBeta', identBeta, ...
        'gtBias', G.bias, 'identBias', identBias);
    if nnz(tp) > 0
        cmp.weightErr = abs(identBeta(tp) - G.beta(tp));
        cmp.signOK = sign(identBeta(tp)) == sign(G.beta(tp));
    else
        cmp.weightErr = []; cmp.signOK = [];
    end
    res.compare.(groups{g}) = cmp;

    fprintf('\n[4-%s] 支撑比对\n', groups{g});
    fprintf('    激活特征数 : 真值 %d, 辨识 %d\n', cmp.nGT, cmp.nIdent);
    fprintf('    正确 %d, 错误 %d, 未辨识 %d\n', cmp.nTP, cmp.nFP, cmp.nFN);
    if cmp.nTP > 0
        fprintf('    权重误差(仅正确项): mean %.4f, max %.4f; 符号一致 %d/%d\n', ...
            mean(cmp.weightErr), max(cmp.weightErr), nnz(cmp.signOK), numel(cmp.signOK));
    end
    fprintf('    bias: 真值 mean|b| = %.4f, 辨识 mean|b| = %.4f\n', ...
        mean(abs(G.bias)), mean(abs(identBias)));
    print_feature_list('正确辨识 (TP)', tp, G.beta, identBeta, muscleOrder);
    print_feature_list('错误辨识 (FP)', fp, G.beta, identBeta, muscleOrder);
    print_feature_list('未辨识   (FN)', fn, G.beta, identBeta, muscleOrder);
end

%% ---- 5. 延迟一致性 ------------------------------------------------------
fprintf('\n[5] 延迟：.scone 全部 %s s；LASSO delaySteps=1 = %.0f ms\n', ...
    mat2str(unique(allDelay)), 1000*median(diff(T.time)));
res.delays = unique(allDelay);

save(fullfile(outDir, 'ground_truth_comparison.mat'), 'res', '-v7.3');
end

% ========================================================================
function col = column_map(labels)
col = containers.Map('KeyType', 'char', 'ValueType', 'int32');
for i = 1:numel(labels), col(labels{i}) = i; end
end

function d = all_reflex_delays(sc)
d = [];
for c = 1:numel(sc)
    d = [d, [sc(c).reflexes.delay]]; %#ok<AGROW>
end
end

function m = state_mask(states)
% 位序 (Landing, Swing, Liftoff, LateStance, EarlyStance)
order = {'Landing','Swing','Liftoff','LateStance','EarlyStance'};
s = strsplit(strtrim(states));
m = char('0' + ismember(order, s));
end

function tf = mask_hits(mask, want)
% 控制器在该组是否生效：掩码与该组状态位有交集即生效。
% 不能用 strcmp——#1 是 S11111（全部状态），它对 stance 和 swing 两组都生效。
tf = any(mask(:) == '1' & want(:) == '1');
end

% ------------------------------------------------------------------------
function F = build_feature_matrix(T, col, muscleOrder)
% 20 列特征矩阵，行序与 extract_lasso_reflex_features 一致（右腿）。
nT = numel(T.time);
F = zeros(nT, 20);
for m = 1:9
    F(:, m)     = T.data(:, col([muscleOrder{m} '_r.fiber_length_norm']));
    F(:, 9 + m) = T.data(:, col([muscleOrder{m} '_r.mtu_force_norm']));
end
F(:, 19) = T.data(:, col('pelvis_tilt'));
F(:, 20) = T.data(:, col('pelvis_tilt_u'));
end

% ------------------------------------------------------------------------
function sc = parse_scone(file)
raw = fileread(file);
raw = regexprep(raw, '#[^\n]*', '');
vars = struct();
tok = regexp(raw, '\$(\w+)\s*=\s*([^\s;]+)', 'tokens');
for i = 1:numel(tok), vars.(tok{i}{1}) = str2double(tok{i}{2}); end

sc = struct('states', {}, 'mask', {}, 'reflexes', struct([]));
while true
    st = regexp(raw, 'ConditionalController\s*\{', 'start', 'once');
    if isempty(st), break; end
    st = st + regexp(raw(st:end), '\{', 'start', 'once') - 1;
    depth = 0; idx = st; n = numel(raw);
    while idx <= n
        ch = raw(idx);
        if ch == '{', depth = depth + 1;
        elseif ch == '}'
            depth = depth - 1;
            if depth == 0, break; end
        end
        idx = idx + 1;
    end
    body = raw(st+1:idx-1);
    raw = raw(idx+1:end);

    stTok = regexp(body, 'states\s*=\s*"([^"]*)"', 'tokens', 'once');
    entry = struct('states', '', 'mask', '', 'reflexes', struct([]));
    if ~isempty(stTok)
        entry.states = strtrim(stTok{1});
        entry.mask = state_mask(entry.states);
    end

    refl = struct('type', {}, 'target', {}, 'source', {}, 'KL', {}, 'L0', {}, ...
                  'KF', {}, 'KP', {}, 'KV', {}, 'P0', {}, 'delay', {});
    blocks = regexp(body, '(MuscleReflex|DofReflex)\s*\{([^}]*)\}', 'tokens');
    for b = 1:numel(blocks)
        r = struct('type', blocks{b}{1}, 'target', '', 'source', '', ...
                   'KL', 0, 'L0', 1, 'KF', 0, 'KP', 0, 'KV', 0, 'P0', 0, 'delay', 0);
        kv = regexp(blocks{b}{2}, '(\w+)\s*=\s*([^\s]+)', 'tokens');
        for j = 1:numel(kv)
            k = kv{j}{1}; v = kv{j}{2};
            if strcmp(k, 'target') || strcmp(k, 'source')
                r.(k) = v;
            elseif isfield(r, k)
                if v(1) == '$'
                    r.(k) = vars.(v(2:end));
                else
                    num = regexp(v, '^~?([-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)', 'tokens', 'once');
                    if isempty(num), r.(k) = NaN; else, r.(k) = str2double(num{1}); end
                end
            end
        end
        if isempty(r.source), r.source = r.target; end
        refl(end+1) = r; %#ok<AGROW>
    end
    entry.reflexes = refl;
    sc(end+1) = entry; %#ok<AGROW>
end
end

% ------------------------------------------------------------------------
function pv = parse_par(file)
% UN.par: <name> <mean> <col2> <std>；name = S<mask>.<target>[-<source>].<param>
fid = fopen(file, 'r');
lines = textscan(fid, '%s', 'Delimiter', '\n'); fclose(fid);
lines = lines{1};
pv = containers.Map('KeyType', 'char', 'ValueType', 'double');
for i = 1:numel(lines)
    ln = strtrim(lines{i});
    if isempty(ln) || ln(1) == '#', continue; end
    t = regexp(ln, '(\S+)\s+(\S+)\s+(\S+)\s+(\S+)', 'tokens', 'once');
    if isempty(t), continue; end
    name = t{1};
    if ~startsWith(name, 'S'), continue; end   % 跳过 stance_load_threshold 等
    pv(name) = str2double(t{2});
end
end

function v = parval(pv, key, pname, fallback)
fn = [key '.' pname];
if isKey(pv, fn), v = pv(fn); else, v = fallback; end
end

% ------------------------------------------------------------------------
function gt = build_ground_truth(sc, pv, muscleOrder)
dofRow = containers.Map({'pelvis_tilt','pelvis_tilt_u'}, num2cell(19:20));

gt = struct();
for g = 1:2
    if g == 1, want = '00011'; else, want = '11100'; end
    beta = zeros(20, 9); bias = zeros(1, 9);
    for c = 1:numel(sc)
        if ~mask_hits(sc(c).mask, want), continue; end
        for r = 1:numel(sc(c).reflexes)
            rf = sc(c).reflexes(r);
            tm = find(strcmp(muscleOrder, rf.target), 1);
            sm = find(strcmp(muscleOrder, rf.source), 1);
            if isempty(tm), continue; end
            if strcmp(rf.source, rf.target)
                key = sprintf('S%s.%s', sc(c).mask, rf.target);
            else
                key = sprintf('S%s.%s-%s', sc(c).mask, rf.target, rf.source);
            end
            if strcmp(rf.type, 'MuscleReflex')
                KL = parval(pv, key, 'KL', rf.KL);
                L0 = parval(pv, key, 'L0', rf.L0);
                KF = parval(pv, key, 'KF', rf.KF);
                if KL ~= 0 && ~isempty(sm)
                    beta(sm, tm) = beta(sm, tm) + KL;
                    bias(tm) = bias(tm) - KL * L0;
                end
                if KF ~= 0 && ~isempty(sm)
                    beta(9 + sm, tm) = beta(9 + sm, tm) + KF;
                end
            else
                % DofReflex 是「目标 - 实测」：KP*(P0 - dof) + KV*(V0 - dof_vel)，
                % 故特征系数为 -KP / -KV，常数项为 +KP*P0。
                % 由 UN.sto 反解确认：肌肉长度/力各项逐位吻合，仅此符号相反。
                if isKey(dofRow, rf.source)
                    KP = parval(pv, key, 'KP', rf.KP);
                    KV = parval(pv, key, 'KV', rf.KV);
                    beta(dofRow(rf.source), tm) = beta(dofRow(rf.source), tm) - KP;
                    bias(tm) = bias(tm) + KP * rf.P0;
                    if KV ~= 0 && isKey(dofRow, [rf.source '_u'])
                        beta(dofRow([rf.source '_u']), tm) = ...
                            beta(dofRow([rf.source '_u']), tm) - KV;
                    end
                end
            end
        end
    end
    if g == 1
        gt.stance = struct('beta', beta, 'bias', bias);
    else
        gt.swing = struct('beta', beta, 'bias', bias);
    end
end
end

% ------------------------------------------------------------------------
function pred = predict_truth(sc, pv, F, t, stateR, muscleOrder, mode, clipLow)
nT = numel(t);
delays = unique(all_reflex_delays(sc));
Fd = struct();
for k = 1:numel(delays)
    d = delays(k);
    if strcmp(mode, 'flat'), d = 0.01; end
    tq = max(t(1), t - d);
    Fi = zeros(nT, 20);
    for j = 1:20
        Fi(:, j) = interp1(t, F(:, j), tq, 'linear', 'extrap');
    end
    Fd.(sprintf('d%d', k)) = Fi;
end

dofRow = containers.Map({'pelvis_tilt','pelvis_tilt_u'}, num2cell(19:20));
acc = {zeros(nT, 9), zeros(nT, 9)};
for phase = 1:2
    if phase == 1, want = '00011'; else, want = '11100'; end
    for c = 1:numel(sc)
        if ~mask_hits(sc(c).mask, want), continue; end
        for r = 1:numel(sc(c).reflexes)
            rf = sc(c).reflexes(r);
            tm = find(strcmp(muscleOrder, rf.target), 1);
            sm = find(strcmp(muscleOrder, rf.source), 1);
            if isempty(tm), continue; end
            if strcmp(rf.source, rf.target)
                key = sprintf('S%s.%s', sc(c).mask, rf.target);
            else
                key = sprintf('S%s.%s-%s', sc(c).mask, rf.target, rf.source);
            end
            dk = find(abs(delays - rf.delay) < 1e-12, 1);
            Fi = Fd.(sprintf('d%d', dk));
            if strcmp(rf.type, 'MuscleReflex')
                KL = parval(pv, key, 'KL', rf.KL);
                L0 = parval(pv, key, 'L0', rf.L0);
                KF = parval(pv, key, 'KF', rf.KF);
                if KL ~= 0 && ~isempty(sm)
                    acc{phase}(:, tm) = acc{phase}(:, tm) + KL * (Fi(:, sm) - L0);
                end
                if KF ~= 0 && ~isempty(sm)
                    acc{phase}(:, tm) = acc{phase}(:, tm) + KF * Fi(:, 9 + sm);
                end
            else
                if isKey(dofRow, rf.source)
                    KP = parval(pv, key, 'KP', rf.KP);
                    KV = parval(pv, key, 'KV', rf.KV);
                    acc{phase}(:, tm) = acc{phase}(:, tm) + ...
                        KP * (rf.P0 - Fi(:, dofRow(rf.source)));
                    if KV ~= 0
                        acc{phase}(:, tm) = acc{phase}(:, tm) - KV * Fi(:, dofRow([rf.source '_u']));
                    end
                end
            end
        end
    end
end

isStance = stateR <= 1;
pred = zeros(nT, 9);
pred(isStance, :)  = acc{1}(isStance, :);
pred(~isStance, :) = acc{2}(~isStance, :);
pred = min(max(pred, clipLow), 1);
end

% ------------------------------------------------------------------------
function print_feature_list(title, mask, gtBeta, identBeta, muscleOrder)
idx = find(mask);
if isempty(idx), return; end
jn = {'pelvis_tilt','pelvis_tilt_u'};
fprintf('    %s (%d):\n', title, numel(idx));
for k = 1:numel(idx)
    [row, col] = ind2sub(size(mask), idx(k));
    if row <= 9
        fname = sprintf('%s.fiber_length_norm', muscleOrder{row});
    elseif row <= 18
        fname = sprintf('%s.mtu_force_norm', muscleOrder{row - 9});
    else
        fname = jn{row - 18};
    end
    fprintf('      %-32s -> %-12s 真值 %+8.4f  辨识 %+8.4f\n', ...
        fname, muscleOrder{col}, gtBeta(row, col), identBeta(row, col));
end
end
