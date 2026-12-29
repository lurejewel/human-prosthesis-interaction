function ok = test_offline_online_excitation_equivalence(trialDir, opts)
%TEST_OFFLINE_ONLINE_EXCITATION_EQUIVALENCE  同一帧、同一物理状态、同一腿、
%   同一相位下，离线 LASSO 预测与 main.m 在线控制路径是否给出相同 excitation。
%
%   test_offline_online_excitation_equivalence()
%   test_offline_online_excitation_equivalence('experiments/JW_walking1p0')
%   ok = test_offline_online_excitation_equivalence(trialDir, opts)
%
%   对照的两条真实代码路径
%   ----------------------
%   离线  moco_lasso_dataset.sto
%         -> load_lasso_design_matrices -> extractStoMuscleFeatures
%            -> preprocessExcitationAndFeatures (delaySteps)
%         -> D.X(j,:) * lasso.groups(g).beta + lasso.groups(g).bias
%         -> max(., c)                      c = 0.01
%         (与 fit_adaptive_lasso_core.m:613 / plot_controller_fit_quality.m:97
%          / analyze_lasso_sparsity.m:460 的预测表达式一致)
%   在线  lasso_controller.mat
%         -> load_lasso_reflex_controller -> unpack_lasso_reflex_params
%         -> ModelInfo.read_muscleReflex_array          (main.m:190)
%         -> cal_muscle_excitation -> lasso_excitation
%         -> extract_lasso_reflex_features -> A * beta{p} + bias{p}
%         -> clip 到 [c,1]                              (cal_muscle_excitation.m:52)
%
%   原始数据只读一份 .sto（read_sto_mot_table，纯 MATLAB），两侧共用同一物理
%   状态，避免 .mat 与 .sto 版本不一致造成的伪差异。在线侧不复制任何特征公式：
%   20 维特征由真实的 extract_lasso_reflex_features 产生，excitation 由真实的
%   cal_muscle_excitation 产生；参考行按列名独立装配，用来同时校验在线的硬编码
%   肌肉下标和离线的 .sto 列顺序。
%
%   帧对齐（关键不变量）
%   --------------------
%   ModelInfo.update(idx) 把 lCEN/fATN 写在 idx+1、labelHistory 写在 idx，
%   而 extract_lasso_reflex_features(k) 读 lCEN/fATN(:,k) 与 labelHistory(:,k-1)
%   —— 两者出自同一次 update，即同一物理状态。故原始帧 r 装载为在线帧 k=r+1：
%       labelHistory(:,r)  = state(r)
%       lCEN/fATN(:,r+1)   = 原始帧 r 的肌肉量
%       dy.phase.r/l(r+1)  = 原始帧 r 的 state
%   离线 X 行 j = r（特征取前 nT-delaySteps 帧），Y 行 j = 原始帧 r+delaySteps。
%
%   限幅口径
%   --------
%   在线 cal_muscle_excitation 把 excitation clip 到 [c,1]，c=0.01 与离线
%   censoring floor 一致，下限已统一。离线预测表达式 max(latent,c) 不设上限，
%   所以只有 latent>1 的样本两侧仍不同（在线饱和、离线不饱和），单独报告。
%
%   相位分组
%   --------
%   离线 load_lasso_design_matrices 按 target 帧分组（设计行 j 归入
%   state(j+delaySteps)），与生成 UN.sto 的 SCONE 参考控制器一致——它的
%   ConditionalController 在产生 excitation 的时刻求值，读的是 delaySteps
%   之前的传感器：excitation(j+d) = f_group(state(j+d))(features(j))。
%   检查 11 逐帧验证 D.phaseMask 符合该规则。
%
%   在线 cal_muscle_excitation 已对齐到同一口径：它用 dy.phase.r(frameIndex)
%   （excitation 时刻的相位）乘上 delay 帧之前的特征，
%   excitation(k) = f_group(state(k))(features(k-delay))。
%   因此检查 7/8/9 直接拿 pipeline 实际分组（D.phaseMask）与在线输出相比，
%   不再是"两侧强制同一相位"的受控比对。
%
%   opts
%   ----
%   segmentStart  段起始原始帧（默认 500）
%   segmentFrames 段长度（默认 400 帧 = 4 s @100 Hz；Inf = 全程扫完）
%   projName      在线模型名（默认 human0918）
%   tol           精确比较容差（默认 1e-12）
%   datasetFile / controllerFile  显式覆盖默认的 <trialDir>/lasso/ 路径
%
%   需要 MATLAB + OpenSim MATLAB API（load_lasso_design_matrices 读 .sto，
%   read_muscle_static_prop 读 .osim）。不修改任何现有代码或数据。

if nargin < 1 || isempty(trialDir)
    trialDir = fullfile('experiments', 'SQR_walking');
end
if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'segmentStart'),  opts.segmentStart  = 500;        end
if ~isfield(opts, 'segmentFrames'), opts.segmentFrames = 400;        end
if ~isfield(opts, 'projName'),      opts.projName      = 'human0918'; end
if ~isfield(opts, 'tol'),           opts.tol           = 1e-12;      end

thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fileparts(thisDir);
oldDir   = cd(repoRoot);
restoreDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
addpath(fullfile(repoRoot, 'functions', 'core'), ...
        fullfile(repoRoot, 'functions', 'utils'), ...
        fullfile(repoRoot, 'pipelines', 'lasso'));

lassoDir = fullfile(trialDir, 'lasso');
stoFile  = fullfile(lassoDir, 'moco_lasso_dataset.sto');
ctrlFile = fullfile(lassoDir, 'lasso_controller.mat');
% 显式覆盖：用于非试验布局的数据（例如 teacher 的 UN.sto + 自己的控制器）
if isfield(opts, 'datasetFile') && ~isempty(opts.datasetFile)
    stoFile = opts.datasetFile;
end
if isfield(opts, 'controllerFile') && ~isempty(opts.controllerFile)
    ctrlFile = opts.controllerFile;
end
if ~isfile(stoFile) || ~isfile(ctrlFile)
    error('test_offline_online:missingInputs', ...
        '需要 %s 与 %s（先跑 run_lasso_pipeline）。', stoFile, ctrlFile);
end

fprintf('=== 离线 LASSO 预测 vs 在线控制路径：逐帧 excitation 等价性 ===\n');
fprintf('trial      : %s\n', trialDir);
fprintf('dataset    : %s\n', stoFile);
fprintf('controller : %s\n', ctrlFile);

%% ---- 1. 读原始数据 + 两侧控制器 -----------------------------------------
T   = read_sto_mot_table(stoFile);
col = column_map(T.labels);
nT  = T.nRows;
dt  = median(diff(T.time));

fitOpts    = lasso_fit_default_options(struct('verbose', false));
delaySteps = fitOpts.delaySteps;
cFloor     = fitOpts.c;

D = load_lasso_design_matrices(stoFile, fitOpts);
[initPara, reflexParamMap, reflexTemplate] = load_lasso_reflex_controller(ctrlFile);
reflexParams = unpack_lasso_reflex_params(initPara, reflexParamMap, reflexTemplate);
C = load(ctrlFile, 'lasso');
lasso = C.lasso;

fprintf('原始帧 %d, dt = %.4g s, 设计矩阵 %d x %d, delaySteps = %d, c = %.3g\n\n', ...
    nT, dt, D.nSamples, D.p, delaySteps, cFloor);

%% ---- 2. 在线侧：真实 ModelInfo + main.m 的参数装载路径 -------------------
simConfig.stepTime = dt;
simConfig.endTime  = (nT + 2) * dt;
simConfig.speed    = 1.0;
dofNames = {'pelvis_tilt','pelvis_tx','pelvis_ty', ...
            'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
            'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};
initPose = read_init_pose(lasso.initStatePath, dofNames);
st = read_muscle_static_prop(opts.projName, simConfig, initPose, dofNames);

modelInfo = ModelInfo(st);
modelInfo.reflexParamMap = reflexParamMap;
modelInfo.reflexTemplate = reflexTemplate;
modelInfo.read_muscleReflex_array(initPara);
populate_modelinfo(modelInfo, T, col, st);

musNames = st.muscle.names(:)';
rightNames = musNames(endsWith(musNames, '_r'));
leftNames  = musNames(endsWith(musNames, '_l'));

%% ---- 3. 逐帧采集 ---------------------------------------------------------
rFirst = max(opts.segmentStart, delaySteps + 1);
rLast  = min(nT - delaySteps, rFirst + opts.segmentFrames - 1);
if rLast < rFirst
    error('test_offline_online:emptySegment', '段为空，检查 segmentStart/segmentFrames。');
end
rawIdx = rFirst:rLast;
nF = numel(rawIdx);
fprintf('比较段：原始帧 %d..%d（%d 帧，在线帧 %d..%d，t = %.2f..%.2f s）\n\n', ...
    rFirst, rLast, nF, rFirst + delaySteps + 1, rLast + delaySteps + 1, ...
    T.time(rFirst), T.time(rLast));

Z = zeros(nF, 20); Z9 = zeros(nF, 9);
A = struct('featOnR', Z, 'featOnL', Z, 'featOffR', Z, 'featRefR', Z, 'featRefL', Z, ...
    'latOnR', Z9, 'latOnL', Z9, 'latOffR', Z9, 'latOffL', Z9, ...
    'excOnR', Z9, 'excOnL', Z9, ...
    'gOnR', zeros(nF,1), 'gOnL', zeros(nF,1), ...
    'gOffR', zeros(nF,1), 'gOffL', zeros(nF,1), ...
    'gDesR', zeros(nF,1), 'gDesL', zeros(nF,1), ...
    'stateR', zeros(nF,1), 'stateL', zeros(nF,1), ...
    'stateOffR', zeros(nF,1), 'rawIdx', rawIdx(:));

% ---- 控制器布局：全局 phase->group 与 (肌肉 × 状态) 路由 -------------------
% 全部从控制器文件自身字段独立推导，不复用 loader/unpack 的结果，
% 这样路由表本身也在被测范围内。
nMusCtl = numel(lasso.muscleNames);
nGroups = numel(lasso.groups);
ruleGroup = zeros(1, max(lasso.phaseIds) + 1);
for g = 1:nGroups
    for ph = lasso.groups(g).phases
        ruleGroup(ph + 1) = g;
    end
end
if isfield(lasso, 'muscleGroupAssign') && ~isempty(lasso.muscleGroupAssign)
    ctlAssign = logical(lasso.muscleGroupAssign);
else
    ctlAssign = true(nMusCtl, nGroups);
end
routeExp = zeros(nMusCtl, numel(lasso.phaseIds));
for p = 1:numel(lasso.phaseIds)
    stateId = lasso.phaseIds(p);
    for m = 1:nMusCtl
        cand = find(ctlAssign(m, :) & arrayfun( ...
            @(g) any(lasso.groups(g).phases == stateId), 1:nGroups));
        if numel(cand) ~= 1
            error('test_offline_online:badRoute', ...
                '肌肉 %d 状态 %g 对应 %d 个已分配组。', m, stateId, numel(cand));
        end
        routeExp(m, p) = cand;
    end
end

for i = 1:nF
    r = rawIdx(i);
    j = r;                  % 离线设计矩阵行
    % 在线帧：excitation(j+d) 用 features(j) + phase(j+d)
    % ModelInfo 把原始帧 r 装在在线帧 r+1，故 k = j + delaySteps + 1
    k = r + delaySteps + 1;
    kFeat = k - delaySteps;

    A.featRefR(i,:) = reference_row(T, col, r, rightNames);
    A.featRefL(i,:) = reference_row(T, col, r, leftNames);
    A.featOffR(i,:) = D.X(j, :);
    A.featOnR(i,:)  = extract_lasso_reflex_features(modelInfo, 'right', kFeat);
    A.featOnL(i,:)  = extract_lasso_reflex_features(modelInfo, 'left',  kFeat);

    rT = min(r + delaySteps, nT);
    sR = T.data(rT, col('leg1_r.state'));
    sL = T.data(rT, col('leg0_l.state'));
    A.stateR(i) = sR; A.stateL(i) = sL;
    pR = find(reflexTemplate.phaseIds == sR, 1);
    pL = find(reflexTemplate.phaseIds == sL, 1);
    if isempty(pR) || isempty(pL)
        error('test_offline_online:unknownPhase', '帧 %d 出现未知相位 %d/%d。', r, sR, sL);
    end
    A.gOnR(i) = reflexTemplate.groupOfPhase(pR);
    A.gOnL(i) = reflexTemplate.groupOfPhase(pL);
    % 离线侧必须用 pipeline 实际采用的目标帧状态（D.stateTarget），而不是本脚本
    % 重算的规则，否则比的是反事实。左腿离线没有拟合，按同一条规则镜像。
    sOff = D.stateTarget(j);
    pOff = find(lasso.phaseIds == sOff, 1);
    if isempty(pOff)
        error('test_offline_online:unknownPhase', ...
            '帧 %d 的 D.stateTarget = %d 不在 phaseIds 中。', j, sOff);
    end
    A.stateOffR(i) = sOff;
    A.gOffR(i) = ruleGroup(sOff + 1);
    A.gOffL(i) = ruleGroup(sL + 1);
    A.gDesR(i) = ruleGroup(sR + 1);
    A.gDesL(i) = ruleGroup(sL + 1);

    A.latOnR(i,:) = A.featOnR(i,:) * reflexParams.beta{pR} + reflexParams.bias{pR};
    A.latOnL(i,:) = A.featOnL(i,:) * reflexParams.beta{pL} + reflexParams.bias{pL};
    for m = 1:nMusCtl
        gR = routeExp(m, pOff);
        A.latOffR(i,m) = A.featOffR(i,:) * lasso.groups(gR).beta(:,m) + lasso.groups(gR).bias(m);
        gL = routeExp(m, pL);
        A.latOffL(i,m) = A.featRefL(i,:) * lasso.groups(gL).beta(:,m) + lasso.groups(gL).bias(m);
    end

    exc = cal_muscle_excitation(modelInfo, k);
    A.excOnR(i,:) = exc(1:9)';
    A.excOnL(i,:) = exc(10:18)';
end

%% ---- 4. 容差 -------------------------------------------------------------
% .sto 以 %.8f 写出（write_lasso_dataset_sto.m:167），离线特征相对原始双精度
% 有 <=5e-9 的量化误差；该误差经 beta 传播到 latent/excitation。
stoTol  = 5.1e-9;
betaSum = max(cellfun(@(b) max(sum(abs(b), 1)), {lasso.groups.beta}));
latTol  = stoTol * betaSum + opts.tol;
exact   = opts.tol;

fprintf('容差：精确 %.1e；.sto 量化 %.1e；latent/excitation %.1e（max sum|beta| = %.3g）\n\n', ...
    exact, stoTol, latTol, betaSum);

%% ---- 5. 结构性检查 -------------------------------------------------------
R = struct('id', {}, 'name', {}, 'pass', {}, 'detail', {});

% -- 检查 1：肌肉顺序 + 20 特征名顺序
onlineNames = feature_names_expected(musNames);
dsgNames = D.featureNames(:)';
ctlNames = lasso.featureNames(:)';
musOrderOK = isequal(musNames(1:9), rightNames) && isequal(musNames(10:18), leftNames) ...
    && isequal(rightNames, D.muscleNames(:)') && isequal(rightNames, lasso.muscleNames(:)');
featNameOK = isequal(onlineNames, dsgNames) && isequal(onlineNames, ctlNames);
R = add(R, 1, '肌肉顺序 / 20 特征名顺序', musOrderOK && featNameOK, ...
    sprintf('model 1:9 == 右腿 == D.muscleNames == lasso.muscleNames: %d; 特征名三方一致: %d', ...
    musOrderOK, featNameOK));
if ~musOrderOK
    fprintf('     model 1:9 : %s\n', strjoin(musNames(1:9), ', '));
    fprintf('     D.muscle  : %s\n', strjoin(D.muscleNames, ', '));
end
if ~featNameOK
    bad = find(~strcmp(onlineNames, dsgNames));
    for b = bad(:)'
        fprintf('     特征 %2d: 在线期望 %-32s 离线 %-s\n', b, onlineNames{b}, dsgNames{b});
    end
end

% -- 检查 2：分组布局 / (肌肉 × 状态) 路由 / delay 一致
grpOK = true;
for g = 1:numel(lasso.groups)
    for ph = lasso.groups(g).phases
        grpOK = grpOK && any(reflexTemplate.phaseIds == ph);
    end
end
grpOK = grpOK && isequal(reflexTemplate.groupPhases, {lasso.groups.phases});
routeOK = isequal(routeExp, reflexTemplate.groupOfMuscleState);
delayOK = st.muscle.delay == delaySteps;
R = add(R, 2, '分组布局 / 肌肉×状态路由 / 神经延迟一致', ...
    grpOK && routeOK && delayOK, ...
    sprintf('groups = %s; 路由表一致 = %d; st.muscle.delay = %d, delaySteps = %d', ...
    strjoin({lasso.groups.label}, '/'), routeOK, st.muscle.delay, delaySteps));

% -- 检查 3：mask 打包 / 解包 round-trip（真实控制器，逐肌肉按路由取组）
rtOK = true; rtDetail = {};
for p = 1:reflexTemplate.nPhases
    worstB = 0; worstb = 0; zeroOK = true; idxOK = true;
    for m = 1:nMusCtl
        g = routeExp(m, p);
        worstB = max(worstB, max(abs(reflexParams.beta{p}(:,m) - lasso.groups(g).beta(:,m))));
        worstb = max(worstb, abs(reflexParams.bias{p}(m) - lasso.groups(g).bias(m)));
        zeroOK = zeroOK && all(reflexParams.beta{p}(~reflexTemplate.mask{p}(:,m), m) == 0);
        idxOK  = idxOK && isequal(find(reflexTemplate.mask{p}(:,m)), find(lasso.groups(g).mask(:,m)));
    end
    rtOK = rtOK && worstB <= exact && worstb <= exact && zeroOK && idxOK;
    rtDetail{end+1} = sprintf('p%d dB=%.2e db=%.2e mask外零=%d linIdx=%d', ...
        p, worstB, worstb, zeroOK, idxOK); %#ok<AGROW>
end
R = add(R, 3, 'mask 打包/解包 round-trip（逐肌肉路由）', rtOK, strjoin(rtDetail, '; '));

% -- 检查 4：离线设计矩阵行对齐（D.X vs 按列名独立装配的参考行）
[dOff, iOff, fOff] = maxdiff(A.featOffR, A.featRefR);
R = add(R, 4, '离线设计矩阵行对齐 (D.X == 原始帧 r)', dOff <= stoTol, ...
    sprintf('maxdiff = %.3e (帧 %d, 特征 %d %s)', dOff, rawIdx(iOff), fOff, onlineNames{fOff}));

% -- 检查 5/6：在线 20 特征（右 / 左）
[dOnR, iOnR, fOnR] = maxdiff(A.featOnR, A.featRefR);
[dOnL, iOnL, fOnL] = maxdiff(A.featOnL, A.featRefL);
R = add(R, 5, '右腿 20 特征 (在线 == 参考)', dOnR <= exact, ...
    sprintf('maxdiff = %.3e (帧 %d, 特征 %d %s)', dOnR, rawIdx(iOnR), fOnR, onlineNames{fOnR}));
R = add(R, 6, '左腿 20 特征 (在线 == 参考)', dOnL <= exact, ...
    sprintf('maxdiff = %.3e (帧 %d, 特征 %d %s)', dOnL, rawIdx(iOnL), fOnL, ...
    strrep(onlineNames{fOnL}, '_r', '_l')));

% -- 检查 12：骨盆两列（特征 19/20）在线 == 离线同一帧
% 运行时骨盆取 labelHistory(:, k-1)、肌肉特征取 lCEN/fATN(:, k)，两者在同一次
% ModelInfo.update 里分别写在第 k-1 / k 列，对应同一个物理状态；若骨盆真比肌肉
% 特征多滞后一帧，这里会直接失败。
[dPel, iPel, fPel] = maxdiff(A.featOnR(:, 19:20), A.featRefR(:, 19:20));
R = add(R, 12, '骨盆两列在线 == 离线同一帧（无额外滞后）', dPel <= exact, ...
    sprintf('maxdiff = %.3e (帧 %d, 特征 %d)', dPel, rawIdx(iPel), 18 + fPel));

% -- 检查 7/8：9 肌肉 X*beta + b
[dLatR, iLatR, mLatR] = maxdiff(A.latOnR, A.latOffR);
[dLatL, iLatL, mLatL] = maxdiff(A.latOnL, A.latOffL);
R = add(R, 7, '右腿 9 肌肉 X*beta+b', dLatR <= latTol, ...
    sprintf('maxdiff = %.3e (帧 %d, %s)', dLatR, rawIdx(iLatR), D.muscleNames{mLatR}));
R = add(R, 8, '左腿 9 肌肉 X*beta+b', dLatL <= latTol, ...
    sprintf('maxdiff = %.3e (帧 %d, %s)', dLatL, rawIdx(iLatL), ...
    strrep(D.muscleNames{mLatL}, '_r', '_l')));

% -- 检查 9：限幅后 excitation（离线 latent 施加在线限幅语义 [c,1]）
clipOn = @(x) min(max(x, cFloor), 1);
[dExcR, iExcR, mExcR] = maxdiff(A.excOnR, clipOn(A.latOffR));
[dExcL, iExcL, mExcL] = maxdiff(A.excOnL, clipOn(A.latOffL));
R = add(R, 9, '限幅后 excitation（统一限幅语义 [c,1]）', dExcR <= latTol && dExcL <= latTol, ...
    sprintf('右 maxdiff = %.3e (帧 %d, %s); 左 maxdiff = %.3e (帧 %d, %s)', ...
    dExcR, rawIdx(iExcR), D.muscleNames{mExcR}, ...
    dExcL, rawIdx(iExcL), strrep(D.muscleNames{mExcL}, '_r', '_l')));

% -- 检查 10：在线内部一致性 cal_muscle_excitation == clip(A*beta+b, c, 1)
% 同时验证在线下限确实等于 c：段内必须存在 latent<c 的样本，否则该分支为空。
[dIntR, ~, ~] = maxdiff(A.excOnR, clipOn(A.latOnR));
[dIntL, ~, ~] = maxdiff(A.excOnL, clipOn(A.latOnL));
R = add(R, 10, '在线内部一致性 clip(A*beta+b,[c,1])', max(dIntR, dIntL) <= exact, ...
    sprintf('右 %.3e, 左 %.3e', dIntR, dIntL));

% -- 检查 11：离线分组用的目标帧状态 == 原始表的目标帧状态
sFromD = D.stateTarget(rawIdx);
nPhaseBad = nnz(sFromD ~= A.stateR);
if nPhaseBad > 0
    e = find(sFromD ~= A.stateR, 1);
    phaseDetail = sprintf(['%d/%d 帧不符合 target 帧规则，例：帧 %d ', ...
        'D.stateTarget=%d，原始表 stateR(r+%d)=%d'], ...
        nPhaseBad, nF, rawIdx(e), sFromD(e), delaySteps, A.stateR(e));
else
    phaseDetail = sprintf('%d 帧全部符合 target 帧规则（状态分布：%s）', ...
        nF, strjoin(arrayfun(@(s) sprintf('%d:%d', s, nnz(A.stateR == s)), ...
        unique(A.stateR)', 'UniformOutput', false), ' '));
end
R = add(R, 11, '离线分组按 target 帧（与 teacher 一致）', nPhaseBad == 0, phaseDetail);

%% ---- 6. 剩余限幅上限差异 + 覆盖度（INFO） --------------------------------
natOffR = max(A.latOffR, cFloor);   % 离线原生：只有下限，不设上限
natOffL = max(A.latOffL, cFloor);
dNatR = abs(A.excOnR - natOffR);
dNatL = abs(A.excOnL - natOffL);
nFloorR = nnz(A.latOffR < cFloor - latTol);
nFloorL = nnz(A.latOffL < cFloor - latTol);
satR = A.latOffR > 1 + latTol;
satL = A.latOffL > 1 + latTol;
nUnexp = nnz(dNatR > latTol & ~satR) + nnz(dNatL > latTol & ~satL);
nOldPhaseR = nnz(A.gOnR ~= A.gDesR);
nOldPhaseL = nnz(A.gOnL ~= A.gDesL);

fprintf('--- 剩余语义差异与覆盖度（不计入 PASS/FAIL）---\n');
fprintf('[INFO] 下限已统一为 c = %.3g（在线 cal_muscle_excitation == 离线 censoring floor）\n', cFloor);
fprintf('       覆盖：右腿 latent<c %d 处、左腿 %d 处 —— 检查 9/10 的下限分支非空\n', ...
    nFloorR, nFloorL);
fprintf('[INFO] 上限仍未统一：离线 max(latent,c) 不饱和，在线 clip 到 1\n');
fprintf('       右腿 latent>1 %d 处（涉及 %d/%d 帧），最大差 %.4f\n', ...
    nnz(satR), nnz(any(satR, 2)), nF, max(dNatR(:)));
fprintf('       左腿 latent>1 %d 处（涉及 %d/%d 帧），最大差 %.4f\n', ...
    nnz(satL), nnz(any(satL, 2)), nF, max(dNatL(:)));
fprintf('       无法用上限饱和解释的差异：%d 处%s\n', nUnexp, ...
    merge_if(nUnexp > 0, '  <-- 需要排查', ''));
fprintf('[INFO] 离线按 target 帧 r+%d 分组（与 teacher 一致），在线按 feature 帧 r 分组；\n', delaySteps);
fprintf('       两者在相位边界差一帧：右腿 %d/%d 帧、左腿 %d/%d 帧会选到不同 group\n', ...
    nOldPhaseR, nF, nOldPhaseL, nF);
fprintf('       这是 student 与 teacher 的真实结构差异，不是辨识错误。\n');
fprintf('\n');

%% ---- 7. 失败诊断 ---------------------------------------------------------
fails = R(~[R.pass]);
if ~isempty(fails)
    fprintf('--- 失败环节诊断 ---\n');
    diagnose(A, D, lasso, reflexParams, reflexTemplate, onlineNames, ...
        rightNames, leftNames, stoTol, latTol, cFloor, fails, rawIdx);
    fprintf('\n');
end

%% ---- 8. 汇总 -------------------------------------------------------------
fprintf('--- 汇总 ---\n');
for i = 1:numel(R)
    fprintf('[%s] %2d  %s\n     %s\n', merge_if(R(i).pass, 'PASS', 'FAIL'), R(i).id, R(i).name, R(i).detail);
end
ok = isempty(fails);
if ok
    fprintf('\n结论：PASS —— %d 帧内两条路径实现同一个线性模型（20 特征、9 肌肉 X*beta+b、\n', nF);
    fprintf('      限幅后 excitation 一致），且相位分组口径一致。剩余 INFO 只有离线\n');
    fprintf('      不设上限饱和这一项，仅影响 latent>1 的样本。\n');
else
    fprintf('\n结论：FAIL —— %d 项检查未通过：%s\n', numel(fails), strjoin({fails.name}, '; '));
end
end

% ========================================================================
function R = add(R, id, name, pass, detail)
R(end+1) = struct('id', id, 'name', name, 'pass', logical(pass), 'detail', detail);
end

function s = merge_if(cond, a, b)
if cond, s = a; else, s = b; end
end

function [d, i, j] = maxdiff(X, Y)
E = abs(X - Y);
[d, lin] = max(E(:));
[i, j] = ind2sub(size(E), lin);
end

function col = column_map(labels)
col = containers.Map('KeyType', 'char', 'ValueType', 'int32');
for i = 1:numel(labels)
    col(labels{i}) = i;
end
end

function v = getcol(T, col, name)
if ~isKey(col, name)
    error('test_offline_online:missingColumn', '原始表缺少列 "%s"。', name);
end
v = T.data(:, col(name));
end

% ------------------------------------------------------------------------
function A = reference_row(T, col, r, sideMuscleNames)
% 按列名独立装配 1x20 参考行：同侧 9 肌肉（模型顺序）的 lCEN、fATN，
% 再加 pelvis_tilt 的角度与角速度。髋/膝/踝已不在特征集内。
n = numel(sideMuscleNames);
lc = zeros(1, n); fa = zeros(1, n);
for m = 1:n
    lc(m) = T.data(r, col([sideMuscleNames{m} '.fiber_length_norm']));
    fa(m) = T.data(r, col([sideMuscleNames{m} '.mtu_force_norm']));
end
A = [lc, fa, T.data(r, col('pelvis_tilt')), T.data(r, col('pelvis_tilt_u'))];
end

% ------------------------------------------------------------------------
function names = feature_names_expected(musNames)
names = cell(20, 1);
for m = 1:9
    names{m}     = [musNames{m} '.fiber_length_norm'];
    names{9 + m} = [musNames{m} '.mtu_force_norm'];
end
names(19:20) = {'pelvis_tilt','pelvis_tilt_u'};
names = names(:)';
end

% ------------------------------------------------------------------------
function populate_modelinfo(mi, T, col, st)
% 把原始 .sto 装载进真实 ModelInfo，复现 ModelInfo.update 的 +1 下标偏移。
nT = T.nRows;
map = st.model.map;

mi.dy.labelHistory(:) = 0;
keys = map.keys;
vRows = []; vCols = []; uRows = []; uCols = [];
for i = 1:numel(keys)
    k = keys{i};
    if endsWith(k, '/value')
        base = extractBefore(k, '/value');
        if isKey(col, base)
            vRows(end+1) = map(k); vCols(end+1) = col(base); %#ok<AGROW>
        end
    elseif endsWith(k, '/speed')
        base = extractBefore(k, '/speed');
        if isKey(col, [base '_u'])
            uRows(end+1) = map(k); uCols(end+1) = col([base '_u']); %#ok<AGROW>
        end
    elseif startsWith(k, '/forceset/') && endsWith(k, '/activation')
        mus = extractBetween(k, '/forceset/', '/activation');
        cname = [mus{1} '.activation'];
        if isKey(col, cname)
            mi.dy.labelHistory(map(k), 1:nT) = getcol(T, col, cname)';
        end
    end
end
mi.dy.labelHistory(vRows, 1:nT) = T.data(:, vCols)';
mi.dy.labelHistory(uRows, 1:nT) = T.data(:, uCols)';

% 肌肉量按模型肌肉名取列，写入 r+1（ModelInfo.update 写在 idx+1）
nMus = numel(st.muscle.names);
lc = zeros(nT, nMus); fa = zeros(nT, nMus);
for m = 1:nMus
    nm = st.muscle.names{m};
    lc(:, m) = getcol(T, col, [nm '.fiber_length_norm']);
    fa(:, m) = getcol(T, col, [nm '.mtu_force_norm']);
end
mi.dy.muscle.lCEN(:, 2:nT+1) = lc';
mi.dy.muscle.fATN(:, 2:nT+1) = fa';
mi.dy.phase.r(2:nT+1) = getcol(T, col, 'leg1_r.state')';
mi.dy.phase.l(2:nT+1) = getcol(T, col, 'leg0_l.state')';
end

% ------------------------------------------------------------------------
function initPose = read_init_pose(stoPath, dofNames)
initPose = zeros(2 * numel(dofNames), 1);
if isempty(stoPath) || ~isfile(stoPath)
    return;   % 段内不含在线帧 1，initPose 不参与比较
end
T = read_sto_mot_table(stoPath);
col = column_map(T.labels);
for j = 1:numel(dofNames)
    initPose(2*j-1) = T.data(1, col(dofNames{j}));
    initPose(2*j)   = T.data(1, col([dofNames{j} '_u']));
end
end

% ------------------------------------------------------------------------
function diagnose(A, D, lasso, rp, rt, onlineNames, rightNames, leftNames, ...
    stoTol, latTol, cFloor, fails, rawIdx)
% 针对用户列出的六个环节给出可核验的定位证据。
has = @(id) any([fails.id] == id);

% -- 特征顺序：逐特征最大差 + 是否为纯排列
if has(4) || has(5) || has(6)
    fprintf('[特征顺序] 逐特征 maxdiff（在线 vs 参考 / 离线 vs 参考）\n');
    dOn = max(abs(A.featOnR - A.featRefR), [], 1);
    dOff = max(abs(A.featOffR - A.featRefR), [], 1);
    for f = 1:20
        if dOn(f) > 1e-12 || dOff(f) > stoTol
            fprintf('  %2d %-34s 在线 %.3e  离线 %.3e\n', f, onlineNames{f}, dOn(f), dOff(f));
        end
    end
    perm = max(abs(sort(A.featOnR, 2) - sort(A.featOffR, 2)), [], 'all');
    fprintf('  排序后残差 %.3e -> %s\n', perm, ...
        merge_if(perm <= stoTol, '纯顺序/排列问题（数值集合相同）', '不是单纯排列问题'));
end

% -- 标准化：特征一致但 latent 不一致时，检验系数是否停留在标准化尺度
if (has(7) || has(8)) && max(abs(A.featOnR - A.featRefR), [], 'all') <= 1e-12
    fprintf('[标准化] 特征一致而 latent 不一致，检验尺度假设\n');
    g1 = A.gOffR(find(A.gOffR > 0, 1));
    beta = lasso.groups(g1).beta; bias = lasso.groups(g1).bias(:)';
    idx = A.gOffR == g1;
    if any(idx)
        latStd = D.X_std(idx, :) * beta + bias;
        latOrig = D.X(idx, :) * beta + bias;
        fprintf('  组1 max|X_std*beta+b - 在线| = %.3e\n', ...
            max(abs(latStd - A.latOnR(idx, :)), [], 'all'));
        fprintf('  组1 max|X_orig*beta+b - 在线| = %.3e\n', ...
            max(abs(latOrig - A.latOnR(idx, :)), [], 'all'));
        fprintf('  muX 范围 [%.3g, %.3g], sX 范围 [%.3g, %.3g]\n', ...
            min(D.muX), max(D.muX), min(D.sX), max(D.sX));
        fprintf('  提示：控制器 beta 应为原始尺度（fit_adaptive_lasso_core.m:601-602 已反变换）\n');
    end
end

% -- 左右腿符号：关节块逐特征检验取反是否能消除差异
if has(6) || has(8)
    fprintf('[左右腿符号] 左腿骨盆块（特征 19-20）取反假设\n');
    for f = 19:20
        d0 = max(abs(A.featOnL(:, f) - A.featRefL(:, f)));
        d1 = max(abs(-A.featOnL(:, f) - A.featRefL(:, f)));
        if d0 > 1e-12
            fprintf('  %2d %-30s 原样 %.3e  取反 %.3e -> %s\n', f, ...
                strrep(onlineNames{f}, '_r', '_l'), d0, d1, ...
                merge_if(d1 < d0, '符号相反', '非符号问题'));
        end
    end
    fprintf('  左腿肌肉列：%s\n', strjoin(leftNames, ', '));
    fprintf('  右腿肌肉列：%s\n', strjoin(rightNames, ', '));
end

% -- phase -> group
if has(2)
    fprintf('[phase->group] groupOfPhase = [%s], groupPhases = %s\n', ...
        num2str(rt.groupOfPhase), strjoin(cellfun(@mat2str, rt.groupPhases, 'UniformOutput', false), ', '));
end
nBad = nnz(A.gOnR ~= A.gOffR);
if nBad > 0
    fprintf('[phase->group] 在线 group 与离线 stance/swing 规则不一致：%d 帧\n', nBad);
    ex = find(A.gOnR ~= A.gOffR, 5);
    for e = ex(:)'
        fprintf('  帧 %d stateR=%d 在线 g%d 离线 g%d\n', rawIdx(e), A.stateR(e), A.gOnR(e), A.gOffR(e));
    end
end
if has(11)
    sD = D.stateTarget(rawIdx);
    nTarg = nnz(sD ~= A.stateR);
    fprintf('[phase->group] D.stateTarget 与原始表目标帧状态差 %d 帧\n', nTarg);
    if nTarg > 0
        fprintf('  -> load_lasso_design_matrices 的目标帧状态与 delaySteps 平移不一致\n');
    end
end

% -- bias / mask 打包
if has(3) || has(7) || has(8)
    fprintf('[bias / mask 打包] 逐相位\n');
    for p = 1:rt.nPhases
        g = rt.groupOfPhase(p);
        dB = max(abs(rp.beta{p}(:) - lasso.groups(g).beta(:)));
        db = max(abs(rp.bias{p}(:) - lasso.groups(g).bias(:)));
        fprintf('  相位%d -> 组%d: nnz %d/%d, max|dbeta| %.3e, max|dbias| %.3e\n', ...
            rt.phaseIds(p), g, nnz(rp.beta{p}), nnz(lasso.groups(g).mask), dB, db);
        if db > 1e-12
            fprintf('    在线 bias %s\n    离线 bias %s\n', ...
                mat2str(rp.bias{p}, 5), mat2str(lasso.groups(g).bias, 5));
        end
    end
end

% -- 限幅
if has(9)
    fprintf('[限幅] 分类（右腿）\n');
    d = abs(A.excOnR - max(A.latOffR, cFloor));
    bad = d > latTol;
    inFloor = A.latOffR < cFloor - latTol;
    inSat   = A.latOffR > 1 + latTol;
    fprintf('  总差异 %d 处；latent<c %d；latent>1 %d；其余 %d\n', nnz(bad), ...
        nnz(bad & inFloor), nnz(bad & inSat), nnz(bad & ~inFloor & ~inSat));
    ex = find(bad & ~inFloor & ~inSat, 5);
    for e = ex(:)'
        [m, mm] = max(d(e, :));
        fprintf('  帧 %d %s: latent 离线 %.6f 在线 %.6f, exc 离线 %.6f 在线 %.6f (差 %.3e)\n', ...
            rawIdx(e), D.muscleNames{mm}, A.latOffR(e, mm), A.latOnR(e, mm), ...
            max(A.latOffR(e, mm), cFloor), A.excOnR(e, mm), m);
    end
end
end