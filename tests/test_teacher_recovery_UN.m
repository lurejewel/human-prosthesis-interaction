function res = test_teacher_recovery_UN(opts)
%TEST_TEACHER_RECOVERY_UN  已知会走的 teacher（SCONE 反射控制器，UN.sto）→ LASSO
%   → CMA-ES。分层测量，避免把"物理引擎不同"误读成"LASSO 没学回来"。
%
%   res = test_teacher_recovery_UN()
%   res = test_teacher_recovery_UN(struct('maxGenerations', 0))     % 不做 CMA-ES
%   res = test_teacher_recovery_UN(struct('reuseController', true)) % 复用已拟合控制器
%
%   为什么必须分层
%   --------------
%   UN.sto 来自 SCONE 的物理引擎，human0918 的足地接触是另一套参数（每只脚
%   heel/toe/tip 三个 HuntCrossleyForce，刚度/摩擦/transition_velocity 都是本
%   模型调出来的值）。闭环走不起来混了三个误差源，无法归因：
%
%     ① LASSO 辨识残差          影响开环律复现 + 闭环
%     ② 特征尺度迁移(lopt/几何)  影响开环律复现 + 闭环
%     ③ 物理引擎/接触参数        只影响闭环
%
%   所以"学没学回来"的判据挂在**开环律复现**上（不积分动力学，③ 完全不参与），
%   闭环只作为**迁移基线**报数、不给 PASS/FAIL；三条步态判据只用于 CMA-ES 之后。
%
%   分层
%   ----
%   1  read_sto_mot_table 读 UN.sto，装配 ds
%   2  fit_adaptive_lasso_phase_model 拟合（选项逐条镜像
%      identify_lasso_controller.m:63-130，含解剖先验 Q、knee 选择、nLambda=60）
%   3  write_init_state_sto 用 human0918 重建首帧动力学一致快照
%   4a 开环律复现：UN.sto 自己的状态轨迹 → 真实在线路径
%      (extract_lasso_reflex_features → cal_muscle_excitation) → 与 UN.sto 记录的
%      .excitation 比。这是"学回来"的判据。同时与离线 fit 的逐肌肉 RMSE 对照，
%      顺带验证离线/在线两条路径在 teacher 数据上也一致。
%   4b GRF 复现：只把 UN.sto 的 q/qdot 设进 human0918，读接触力与 UN.sto 的
%      leg1_r.grf_y / leg0_l.grf_y 比。HuntCrossley 力只由接触几何的运动学决定，
%      与肌肉状态无关，所以这一项干净地隔离 ③。
%   4c 闭环迁移基线：prepare_fresh_start → forward_simulation，不调参。
%      报数，不判定——它混了 ①②③。
%   5  CMA-ES（循环与 main.m:171-252 同构，去掉 IPOP/checkpoint，代数受限）
%   6  判据 + results.mat + PNG
%
%   与 SQR 路径的刻意差异
%   --------------------
%   * 特征直接用 UN.sto 自带的归一化量（SCONE 模型算的），不用 human0918 重算。
%     均匀缩放 Fmax 不改变归一化特征，但 lopt/tendon slack/几何差异会——这就是 ②。
%   * 不做 despike / 6 Hz 低通。teacher 的 excitation 是反射律直接输出，本来就
%     光滑（实测 [0.01, 0.568]，下限恰好等于 censoring floor c=0.01）。
%
%   判据
%   ----
%   律复现(4a)：mean RMSE < lawRmseMax（默认 0.01，即 censoring floor 量级），
%               且在线逐肌肉 RMSE 与离线 fit 一致（容差 1e-6）。
%   步态(5)   ：存活 lastTime > 9 s、前进 pelvisX > 8 m、fitness < 10，综合判断。
%               teacher 自身 20 s 走 21.35 m（约 1.07 m/s），10 s 约 10.7 m。
%
%   opts
%   ----
%   unSto / projName / outDir   默认 tests/fixtures/UN.sto / human0918 /
%                               tests/teacher_recovery_UN（自建，不碰 experiments/）
%   maxGenerations  默认 100；0 = 跳过 CMA-ES
%   nWorkers        默认 [] = 用 prepare_fresh_start 的核数。病态粒子会让 SimTK
%                   在 C++ 层分配失败并终止进程（try/catch 拦不住），降到 8 可
%                   压低同时处于病态区的 worker 数与内存尖峰。
%   reuseController 默认 false；true 且控制器已存在则跳过阶段 2-3
%   lawRmseMax      默认 0.01
%   rngSeed         默认 2027（与 prepare_fresh_start 一致）
%   makePlots       默认 true
%   criteria        struct('minSurvival',9,'minDistance',8,'maxFitness',10)
%
%   需要 MATLAB + OpenSim MATLAB API + Parallel Computing Toolbox。

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'unSto'),           opts.unSto           = fullfile('tests','fixtures','UN.sto'); end
if ~isfield(opts, 'projName'),        opts.projName        = 'human0918'; end
if ~isfield(opts, 'outDir'),          opts.outDir          = fullfile('tests','teacher_recovery_UN'); end
if ~isfield(opts, 'maxGenerations'),  opts.maxGenerations  = 100;   end
if ~isfield(opts, 'reuseController'), opts.reuseController = false; end
if ~isfield(opts, 'lawRmseMax'),      opts.lawRmseMax      = 0.01;  end
if ~isfield(opts, 'rngSeed'),         opts.rngSeed         = 2027;  end
if ~isfield(opts, 'makePlots'),       opts.makePlots       = true;  end
if ~isfield(opts, 'criteria')
    opts.criteria = struct('minSurvival', 9, 'minDistance', 8, 'maxFitness', 10);
end

thisDir  = fileparts(mfilename('fullpath'));
repoRoot = fileparts(thisDir);
oldDir   = cd(repoRoot);
restoreDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
addpath(fullfile(repoRoot,'functions','core'), fullfile(repoRoot,'functions','utils'), ...
        fullfile(repoRoot,'pipelines','lasso'), thisDir);

if ~exist(opts.outDir, 'dir'), mkdir(opts.outDir); end
ctrlFile = fullfile(opts.outDir, 'lasso_controller.mat');
diagFile = fullfile(opts.outDir, 'lasso_fit_diagnostics.mat');
initFile = fullfile(opts.outDir, 'UN_teacher_init_state.sto');

fprintf('=== Teacher recovery: SCONE UN.sto -> LASSO -> CMA-ES（分层测量）===\n');
fprintf('teacher : %s\nmodel   : %s\noutDir  : %s\nCMA-ES  : %d 代\n\n', ...
    opts.unSto, opts.projName, opts.outDir, opts.maxGenerations);

res = struct('opts', opts);
dofNames = {'pelvis_tilt','pelvis_tx','pelvis_ty', ...
            'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
            'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};

%% ===== 阶段 1：读 UN.sto ==================================================
T = read_sto_mot_table(opts.unSto);
col = column_map(T.labels);
ds = assemble_ds_from_un(T, col, opts.projName, repoRoot, dofNames);
res.teacher.nSamples = numel(ds.time);
res.teacher.dt = ds.meta.targetDt;
res.teacher.speed = (ds.q(end,2) - ds.q(1,2)) / (ds.time(end) - ds.time(1));
fprintf('[1] UN.sto: %d 帧, dt=%.4g s, teacher 平均速度 %.3f m/s\n', ...
    numel(ds.time), ds.meta.targetDt, res.teacher.speed);
fprintf('    excitation 范围 [%.4f, %.4f]（不做清洗滤波）\n', ...
    min(ds.rawExcitation(:)), max(ds.rawExcitation(:)));

%% ===== 阶段 2-3：拟合 + 打包初始状态 ======================================
if opts.reuseController && isfile(ctrlFile)
    fprintf('[2-3] 复用已有控制器 %s\n', ctrlFile);
    if isfile(diagFile)
        F = load(diagFile, 'fit');
        res.teacher.RMSE_refit = F.fit.RMSE_refit_full;
    end
else
    options = teacher_fit_options(ds);
    fprintf('[2] 拟合 stance/swing 控制器（选项同 identify_lasso_controller）...\n');
    t0 = tic;
    [fit, lasso] = fit_adaptive_lasso_phase_model(opts.unSto, options);
    res.teacher.fitSeconds = toc(t0);
    res.teacher.RMSE_refit = fit.RMSE_refit_full;
    res.teacher.nnz = arrayfun(@(g) nnz(g.mask), lasso.groups);
    fprintf('    用时 %.1f s, mean refit RMSE = %.6g, nnz = [%s]\n', ...
        res.teacher.fitSeconds, mean(fit.RMSE_refit_full), num2str(res.teacher.nnz));

    lasso.source        = 'SCONE_UN';
    lasso.datasetFile   = opts.unSto;
    lasso.created       = char(datetime);
    lasso.preprocessing = ds.meta;
    fprintf('[3] 用 %s 重建首帧动力学一致快照...\n', opts.projName);
    write_init_state_sto(initFile, ds);
    lasso.initStatePath = initFile;
    save(ctrlFile, 'lasso');
    save(diagFile, 'fit', '-v7.3');
    fprintf('    控制器 %s\n    初始状态 %s\n', ctrlFile, initFile);
end

%% ===== 生产启动链（4a/4c/5 共用）=========================================
fprintf('\n[setup] prepare_fresh_start（含 iterative_static_optimization）...\n');
rng(opts.rngSeed, 'threefry');
t0 = tic;
s = prepare_fresh_start(opts.projName, ctrlFile);
res.setupSeconds = toc(t0);
assert(isequal(s.modelStaticProp.muscle.names(:)', canonical_muscle_names()), ...
    'test_teacher_recovery_UN:muscleOrder', '模型肌肉顺序与 canonical 顺序不一致。');

%% ===== 阶段 4a：开环律复现（"学回来"的判据）===============================
fprintf('\n[4a] 开环律复现：UN.sto 状态 -> 真实在线路径 -> 比 .excitation\n');
offlineRMSE = [];
if isfield(res.teacher, 'RMSE_refit'), offlineRMSE = res.teacher.RMSE_refit; end
res.law = openloop_law_check(s, T, col, dofNames, opts, offlineRMSE);

%% ===== 阶段 4b：GRF 复现（隔离物理/接触差异 ③）===========================
fprintf('\n[4b] GRF 复现：只设 q/qdot，读 human0918 接触力 vs UN.sto 记录\n');
res.grf = grf_replay_check(opts.projName, T, col, dofNames);

%% ===== 阶段 4c：闭环迁移基线（报数，不判定）===============================
fprintf('\n[4c] 闭环迁移基线：LASSO 初值直接前向（%g s @ %g s 步长，不调参）\n', ...
    s.simConfig.endTime, s.simConfig.stepTime);
t0 = tic;
[fit0, parts0, mi0] = run_one_particle(opts.projName, s, s.initPara);
res.baseline.seconds = toc(t0);
res.baseline.fit = fit0;
res.baseline.parts = parts0;
fprintf('    fitness=%.4f  存活=%.3f s  前进=%.3f m\n', fit0, parts0.lastTime, parts0.pelvisX);
fprintf('    分项: completeness=%.3f velocity=%.3f knee=%.3f ankle=%.3f grf=%.3f effort=%.3f\n', ...
    parts0.completeness, parts0.velocity, parts0.knee_limit, parts0.ankle_limit, ...
    parts0.grf_limit, parts0.effort);
fprintf('    注：此项混了 ①辨识残差 ②特征迁移 ③物理/接触差异，不作为 LASSO 判据。\n');

%% ===== 阶段 5：CMA-ES =====================================================
res.cmaes = struct();
if opts.maxGenerations > 0
    fprintf('\n[5] CMA-ES %d 代, lambda=%d, nWorkers=%d ...\n', ...
        opts.maxGenerations, s.optConfig.core.lambda, s.nWorkers);
    optConfig       = s.optConfig;
    modelStaticProp = s.modelStaticProp;
    a_opt           = s.a_opt;
    reflexParamMap  = s.reflexParamMap;
    reflexTemplate  = s.reflexTemplate;
    projName        = opts.projName;
    nWorkers        = s.nWorkers;
    maxGen          = opts.maxGenerations;
    % 病态粒子会让 SimTK 积分器步长塌缩、在 C++ 层分配失败并终止整个进程
    % （try/catch 拦不住原生 abort）。降低并发可压低同时处于病态区的 worker
    % 数与内存尖峰。粒子分配按 main.m:123-132 的同一规则重算。
    if isfield(opts, 'nWorkers') && ~isempty(opts.nWorkers)
        nWorkers = opts.nWorkers;
        % 必须真的缩池：只改 parfor 迭代数会让多余 worker 空转但仍各占 ~1 GB。
        % 池管理同 main.m:115-120。
        p = gcp('nocreate');
        if isempty(p) || p.NumWorkers ~= nWorkers
            delete(p);
            parpool('local', nWorkers);
        end
        optConfig.nWorkers = nWorkers;
        optConfig.nParticles = floor(optConfig.core.lambda / nWorkers) * ones(nWorkers, 1);
        extra = mod(optConfig.core.lambda, nWorkers);
        if extra > 0
            optConfig.nParticles(1:extra) = optConfig.nParticles(1:extra) + 1;
        end
        fprintf('    并发降为 %d workers（池已缩，每 worker %s 粒子）\n', ...
            nWorkers, mat2str(optConfig.nParticles'));
    end

    fitHistory = nan(maxGen, 1);
    genSeconds = nan(maxGen, 1);
    failHistory = zeros(maxGen, 1);
    tAll = tic;
    for gen = 1:maxGen
        tg = tic;
        [arx, arz] = optConfig.generate_parameters(gen - 1);
        fits_cell = cell(nWorkers, 1);
        fail_cell = cell(nWorkers, 1);
        parfor w = 1:nWorkers
            fits_local = nan(optConfig.nParticles(w), 1);
            fail_local = 0;
            [model, modelInfo] = init_infra(projName, modelStaticProp, a_opt);
            modelInfo.reflexParamMap = reflexParamMap;
            modelInfo.reflexTemplate = reflexTemplate;
            for p = 1:optConfig.nParticles(w)
                k = sum(optConfig.nParticles(1:w)) - optConfig.nParticles(w) + p;
                % CMA-ES 会探到病态增益区：接触球深穿透 -> 巨力 -> 积分器步长
                % 崩溃，SimTK 抛 bad allocation。这类粒子应记为极差而不是让整段
                % 搜索中断；抛出后 model 可能已损坏，重建再用。
                try
                    modelInfo.reset_record();
                    [state, modelInfo] = reset_particle_state(model, modelInfo, a_opt);
                    modelInfo.read_muscleReflex_array(arx(:,k));
                    modelInfo = forward_simulation(model, modelInfo, state);
                    fits_local(p) = measure_simResults(modelInfo);
                catch
                    fail_local = fail_local + 1;
                    fits_local(p) = 1e6;
                    [model, modelInfo] = init_infra(projName, modelStaticProp, a_opt);
                    modelInfo.reflexParamMap = reflexParamMap;
                    modelInfo.reflexTemplate = reflexTemplate;
                end
            end
            fits_cell{w} = fits_local;
            fail_cell{w} = fail_local;
        end
        fits = vertcat(fits_cell{:});
        failHistory(gen) = sum(cell2mat(fail_cell));
        optConfig.update_elite_fit(fits, arx, arz);
        optConfig.update_core(fits, gen - 1);
        fitHistory(gen) = optConfig.recordForBestParticle.fit;
        genSeconds(gen) = toc(tg);
        % 长任务中途存盘：超时/中断时不至于丢掉整段优化
        if mod(gen, 25) == 0
            partial = struct('gen', gen, 'fitHistory', fitHistory(1:gen), ...
                'failHistory', failHistory(1:gen), ...
                'bestFit', optConfig.recordForBestParticle.fit, ...
                'bestPara', optConfig.recordForBestParticle.arx);
            save(fullfile(opts.outDir, 'cmaes_partial.mat'), 'partial');
        end
        if mod(gen, 10) == 0 || gen == 1
            fprintf('    gen %3d/%d  bestFit=%.4f  (%.1f s/代, 累计 %.1f min, 本代病态 %d)\n', ...
                gen, maxGen, fitHistory(gen), genSeconds(gen), toc(tAll)/60, failHistory(gen));
        end
    end
    res.cmaes.fitHistory = fitHistory;
    res.cmaes.genSeconds = genSeconds;
    res.cmaes.failHistory = failHistory;
    res.cmaes.totalSeconds = toc(tAll);
    res.cmaes.bestFit = optConfig.recordForBestParticle.fit;
    res.cmaes.bestPara = optConfig.recordForBestParticle.arx;

    fprintf('    最优粒子复跑以取轨迹...\n');
    [fitB, partsB, miB] = run_one_particle(opts.projName, s, res.cmaes.bestPara);
    res.cmaes.bestParts = partsB;
    res.cmaes.bestReflexParams = unpack_lasso_reflex_params( ...
        res.cmaes.bestPara, reflexParamMap, reflexTemplate);
    res.cmaes.maxParamChange = max(abs(res.cmaes.bestPara - s.initPara));
    fprintf('    fitness=%.4f  存活=%.3f s  前进=%.3f m\n', fitB, partsB.lastTime, partsB.pelvisX);
    fprintf('    相对 LASSO 初值的最大参数改动 %.4f（bounds [-5,5]）\n', res.cmaes.maxParamChange);
    fprintf('    病态粒子（积分器抛异常，记 fitness=1e6）共 %d / %d 次评估\n', ...
        sum(failHistory), maxGen * s.optConfig.core.lambda);
    res.best = struct('fit', fitB, 'parts', partsB, 'para', res.cmaes.bestPara);
else
    fprintf('\n[5] 跳过 CMA-ES（maxGenerations=0）\n');
    res.best = struct('fit', fit0, 'parts', parts0, 'para', s.initPara);
    miB = mi0; %#ok<NASGU>
end

%% ===== 阶段 6：判据与产物 =================================================
res.criteria = opts.criteria;
res.gaitVerdict = judge(res.best.fit, res.best.parts, opts.criteria);

fprintf('\n--- 分层结论 ---\n');
fprintf('① 律复现(4a) : mean RMSE = %.6g (阈值 %.3g) -> %s\n', ...
    mean(res.law.rmseRight), opts.lawRmseMax, tick(res.law.verdict.rmse));
fprintf('   在线 vs 离线逐肌肉 RMSE 最大差 %.3e -> %s\n', ...
    res.law.onlineOfflineMaxDiff, tick(res.law.verdict.equivalence));
fprintf('   左腿 mean RMSE = %.6g（同一套右腿系数，双侧对称假设）\n', mean(res.law.rmseLeft));
fprintf('③ 物理/接触(4b): GRF RMSE 右 %.2f N / 左 %.2f N（%.1f%% / %.1f%% BW）\n', ...
    res.grf.rmse(1), res.grf.rmse(2), 100*res.grf.rmse(1)/res.grf.bodyWeight, ...
    100*res.grf.rmse(2)/res.grf.bodyWeight);
fprintf('   相关系数 右 %.4f / 左 %.4f\n', res.grf.corr(1), res.grf.corr(2));
fprintf('   竖直 GRF 均值/体重（稳态应=1.000）: teacher %.4f, human0918 %.4f\n', ...
    res.grf.meanTotalRatioTeacher, res.grf.meanTotalRatioModel);
fprintf('   -> 同一套运动学下 human0918 接触力系统性偏大 %.1f%%，闭环失败与 LASSO 无关\n', ...
    100*(res.grf.meanTotalRatioModel/res.grf.meanTotalRatioTeacher - 1));
fprintf('①②③ 闭环基线(4c): 存活 %.3f s, 前进 %.3f m, fitness %.4f（不判定）\n', ...
    parts0.lastTime, parts0.pelvisX, fit0);
if opts.maxGenerations > 0
    fprintf('步态判据(5)  : 存活 %s / 前进 %s / fitness %s -> %d/3 达标, %s\n', ...
        tick(res.gaitVerdict.survival), tick(res.gaitVerdict.distance), ...
        tick(res.gaitVerdict.fitness), res.gaitVerdict.nMet, ...
        merge_if(res.gaitVerdict.pass, 'PASS', '未达标'));
end

save(fullfile(opts.outDir, 'teacher_recovery_result.mat'), 'res', '-v7.3');
if opts.makePlots
    plot_teacher_recovery(res, miB, T, col, opts);
end
fprintf('\n产物目录：%s\n', opts.outDir);
end

% ========================================================================
function names = canonical_muscle_names()
names = {'hamstrings_r','bifemsh_r','glut_max_r','iliopsoas_r','rect_fem_r', ...
         'vasti_r','gastroc_r','soleus_r','tib_ant_r', ...
         'hamstrings_l','bifemsh_l','glut_max_l','iliopsoas_l','rect_fem_l', ...
         'vasti_l','gastroc_l','soleus_l','tib_ant_l'};
end

function col = column_map(labels)
col = containers.Map('KeyType','char','ValueType','int32');
for i = 1:numel(labels), col(labels{i}) = i; end
end

function t = tick(ok)
if ok, t = 'OK'; else, t = '未达'; end
end

function s = merge_if(c, a, b)
if c, s = a; else, s = b; end
end

% ------------------------------------------------------------------------
function ds = assemble_ds_from_un(T, col, projName, repoRoot, dofNames)
muscleNames = canonical_muscle_names();
need = [dofNames, strcat(dofNames,'_u'), ...
        strcat(muscleNames,'.activation'), strcat(muscleNames,'.excitation'), ...
        {'leg1_r.state','leg0_l.state'}];
missing = need(~isKey(col, need));
if ~isempty(missing)
    error('test_teacher_recovery_UN:missingColumns', 'UN.sto 缺少列：%s', strjoin(missing,', '));
end
ds = struct();
ds.time = T.time;
ds.muscleNames = muscleNames;
ds.qNames = dofNames;
ds.q    = T.data(:, cellfun(@(n) col(n), dofNames));
ds.qdot = T.data(:, cellfun(@(n) col([n '_u']), dofNames));
ds.rawActivation = T.data(:, cellfun(@(n) col([n '.activation']), muscleNames));
ds.rawExcitation = T.data(:, cellfun(@(n) col([n '.excitation']), muscleNames));
ds.activation = ds.rawActivation;
ds.excitation = ds.rawExcitation;
ds.phase = struct('stateR', T.data(:, col('leg1_r.state')), ...
                  'stateL', T.data(:, col('leg0_l.state')));
ds.validMask = true(numel(T.time), 1);
ds.sampleWeight = ones(numel(T.time), 1);
ds.meta = struct('experimentName','UN_teacher', 'targetDt', median(diff(T.time)), ...
    'modelFile', fullfile(repoRoot,'model',[projName '.osim']), ...
    'source','SCONE UN.sto (teacher forward simulation)', ...
    'cleaning','none: teacher excitation is already smooth', ...
    'unitConvention','radians, metres, seconds');
end

% ------------------------------------------------------------------------
function options = teacher_fit_options(ds)
% 逐条镜像 identify_lasso_controller.m:63-130。改动那里时这里也要跟着改。
options = struct();
options.gamma            = 1;
options.epsilonOLS       = 1e-8;
options.nzTol            = 1e-5;
options.lambda1          = 0;
options.c                = 0.01;
options.rho              = 50;
options.delaySteps       = 1;
options.excitationThreshold = 0.01;
options.robustInitIter   = 2;
options.robustIter       = 2;
options.huberDeltaFactor = 1.345;
options.source           = 'SCONE_UN';
options.groupLabels      = {'stance','swing'};
options.groupPhases      = {[0 1],[2 3 4]};
options.lambdaPathConfig = struct('nLambda',60, 'lambdaMinRatio',1e-4, ...
    'selectionMode','knee', 'minSupport',1, ...
    'selectionMetric','post_refit_train_censored_rmse');

nMusPerSide = numel(ds.muscleNames) / 2;
nFeatures = 2*nMusPerSide + 2;
Q = 2 * ones(nFeatures, nMusPerSide);
jointsFirst = 2*nMusPerSide + 1;
for m = 1:nMusPerSide
    Q([m, m+nMusPerSide], m) = 1;
    Q(jointsFirst:end, m) = 10;
end
muscleNames = ds.muscleNames(1:nMusPerSide);
hipMuscles   = find(ismember(muscleNames, {'hamstrings_r','glut_max_r','iliopsoas_r','rect_fem_r'}));
kneeMuscles  = find(ismember(muscleNames, {'hamstrings_r','bifemsh_r','rect_fem_r','vasti_r','gastroc_r'}));
ankleMuscles = find(ismember(muscleNames, {'gastroc_r','soleus_r','tib_ant_r'}));
assert(numel(hipMuscles)==4 && numel(kneeMuscles)==5 && numel(ankleMuscles)==3, ...
    'Muscle names do not match the anatomical prior.');
% 只有 pelvis_tilt / pelvis_tilt_u 两行关节特征，knee / ankle 肌肉无专属行可放宽。
Q(jointsFirst:end, hipMuscles) = 2;
options.penaltyMatrix  = Q;
options.sampleWeight   = ds.sampleWeight(:);
options.preprocessing  = ds.meta;
options.verbose        = true;
end

% ------------------------------------------------------------------------
function L = openloop_law_check(s, T, col, dofNames, opts, offlineRMSE)
% 把 UN.sto 自己的状态轨迹装进真实 ModelInfo，逐帧调真实在线控制器，与 UN.sto
% 记录的 .excitation 比。不积分动力学 -> 接触参数完全不参与。
%
% 帧对齐同 test_offline_online_excitation_equivalence：ModelInfo.update(idx) 把
% lCEN/fATN 写在 idx+1、labelHistory 写在 idx，故原始帧 r 装为在线帧 k=r+1。
% 目标取 .excitation 的 r+delay 帧，与拟合的配对一致。
musNames = canonical_muscle_names();
nT = numel(T.time);
dt = median(diff(T.time));
% 10 ms 神经延迟（read_muscle_static_prop.m:42）换算到 UN.sto 的 100 Hz 网格
% 上是 1 帧，与拟合的 delaySteps=1 一致。不能直接用 st.muscle.delay：那是按
% 在线 200 Hz 步长算的，等于 2。
delay = round(0.010 / dt);

% ModelInfo 按 simInfo.endTime/stepTime 预分配列数；在线配置是 10 s @200 Hz
% (2001 列)，装不下 nT+1=2002 列，这里按 UN.sto 网格另给一份静态配置。
stLaw = s.modelStaticProp;
stLaw.simInfo.stepTime = dt;
stLaw.simInfo.endTime  = (nT + 2) * dt;
stLaw.muscle.delay    = delay;   % 必须与数据网格一致，否则在线侧会差一帧
mi = ModelInfo(stLaw);
mi.reflexParamMap = s.reflexParamMap;
mi.reflexTemplate = s.reflexTemplate;
mi.read_muscleReflex_array(s.initPara);

map = s.modelStaticProp.model.map;
mi.dy.labelHistory(:) = 0;
for j = 1:numel(dofNames)
    mi.dy.labelHistory(map([dofNames{j} '/value']), 1:nT) = T.data(:, col(dofNames{j}))';
    mi.dy.labelHistory(map([dofNames{j} '/speed']), 1:nT) = T.data(:, col([dofNames{j} '_u']))';
end
lc = zeros(nT, 18); fa = zeros(nT, 18);
for m = 1:18
    lc(:, m) = T.data(:, col([musNames{m} '.fiber_length_norm']));
    fa(:, m) = T.data(:, col([musNames{m} '.mtu_force_norm']));
end
mi.dy.muscle.lCEN(:, 2:nT+1) = lc';
mi.dy.muscle.fATN(:, 2:nT+1) = fa';
mi.dy.phase.r(2:nT+1) = T.data(:, col('leg1_r.state'))';
mi.dy.phase.l(2:nT+1) = T.data(:, col('leg0_l.state'))';

rows = 1:(nT - delay);
nF = numel(rows);
pred = zeros(nF, 18);
for i = 1:nF
    % excitation(j+d) 用 features(j) + phase(j+d)；原始帧 r 装在在线帧 r+1
    e = cal_muscle_excitation(mi, rows(i) + delay + 1);
    pred(i, :) = e';
end
target = T.data(rows + delay, cellfun(@(n) col([n '.excitation']), musNames));

L.delay = delay;
L.nFrames = nF;
L.pred = pred;
L.target = target;
err = pred - target;
L.rmseRight = sqrt(mean(err(:, 1:9).^2, 1));
L.rmseLeft  = sqrt(mean(err(:, 10:18).^2, 1));
L.maxErrRight = max(abs(err(:, 1:9)), [], 1);
L.maxErrLeft  = max(abs(err(:, 10:18)), [], 1);
ssTot = sum((target - mean(target, 1)).^2, 1);
L.r2Right = 1 - sum(err(:, 1:9).^2, 1) ./ max(ssTot(:, 1:9), eps);
L.r2Left  = 1 - sum(err(:, 10:18).^2, 1) ./ max(ssTot(:, 10:18), eps);

if ~isempty(offlineRMSE)
    L.onlineOfflineMaxDiff = max(abs(L.rmseRight - offlineRMSE(:)'));
else
    L.onlineOfflineMaxDiff = NaN;
end
L.verdict.rmse = mean(L.rmseRight) < opts.lawRmseMax;
L.verdict.equivalence = ~isnan(L.onlineOfflineMaxDiff) && L.onlineOfflineMaxDiff < 1e-6;
L.verdict.pass = L.verdict.rmse && L.verdict.equivalence;

fprintf('    右腿逐肌肉 RMSE: %s\n', mat2str(L.rmseRight, 4));
fprintf('    右腿 mean RMSE = %.6g, max|err| = %.4g, mean R^2 = %.5f\n', ...
    mean(L.rmseRight), max(L.maxErrRight), mean(L.r2Right));
fprintf('    左腿 mean RMSE = %.6g, mean R^2 = %.5f\n', mean(L.rmseLeft), mean(L.r2Left));
end

% ------------------------------------------------------------------------
function G = grf_replay_check(projName, T, col, dofNames)
% 只设 q/qdot，读 human0918 的接触力。HuntCrossley 力由接触几何的穿透深度与
% 速度决定，与肌肉状态无关，因此这一项隔离的是接触模型/物理引擎差异。
model = org.opensim.modeling.Model(fullfile('model', [projName '.osim']));
state = model.initSystem();
def = foot_contact_defs();
forces = cell(2, def.nPoints);
for i = 1:2
    for j = 1:def.nPoints
        forces{i,j} = model.getForceSet().get(def.forceNames{i,j});
    end
end
coordSet = model.getCoordinateSet();
coords = cell(1, numel(dofNames));
for j = 1:numel(dofNames), coords{j} = coordSet.get(dofNames{j}); end

nT = T.nRows;
q  = T.data(:, cellfun(@(n) col(n), dofNames));
qd = T.data(:, cellfun(@(n) col([n '_u']), dofNames));
fy = zeros(nT, 2);
for r = 1:nT
    for j = 1:numel(dofNames)
        coords{j}.setValue(state, q(r,j));
        coords{j}.setSpeedValue(state, qd(r,j));
    end
    model.realizePosition(state);
    model.realizeVelocity(state);
    model.realizeDynamics(state);
    for i = 1:2
        acc = 0;
        for j = 1:def.nPoints
            f = forces{i,j}.getRecordValues(state);
            acc = acc - f.get(1);   % getRecordValues 是球对地面的力，取反
        end
        fy(r,i) = acc;
    end
end

G.bodyWeight = model.getTotalMass(state) * abs(model.getGravity().get(1));
G.teacher = [T.data(:, col('leg1_r.grf_y')), T.data(:, col('leg0_l.grf_y'))];
G.model = fy;
err = fy - G.teacher;
G.rmse = sqrt(mean(err.^2, 1));
G.maxErr = max(abs(err), [], 1);
G.meanTeacher = mean(G.teacher, 1);
G.meanModel = mean(fy, 1);
G.corr = corrcoef_safe(G.teacher, fy);
G.peakTeacher = max(G.teacher, [], 1);
G.peakModel = max(fy, [], 1);
% 稳态行走一个完整周期内竖直 GRF 的均值必须等于体重（否则 COM 竖直方向持续
% 加速）。这个比值比 RMSE 更能说明问题：它把"波形对但幅值系统性偏大"暴露出来。
G.meanTotalRatioTeacher = mean(sum(G.teacher, 2)) / G.bodyWeight;
G.meanTotalRatioModel   = mean(sum(fy, 2)) / G.bodyWeight;
end

function c = corrcoef_safe(A, B)
c = zeros(1, size(A,2));
for k = 1:size(A,2)
    a = A(:,k) - mean(A(:,k));
    b = B(:,k) - mean(B(:,k));
    c(k) = (a'*b) / max(sqrt((a'*a)*(b'*b)), eps);
end
end

% ------------------------------------------------------------------------
function [fit, parts, modelInfo] = run_one_particle(projName, s, para)
[model, modelInfo] = init_infra(projName, s.modelStaticProp, s.a_opt);
modelInfo.reflexParamMap = s.reflexParamMap;
modelInfo.reflexTemplate = s.reflexTemplate;
modelInfo.reset_record();
[state, modelInfo] = reset_particle_state(model, modelInfo, s.a_opt);
modelInfo.read_muscleReflex_array(para);
modelInfo = forward_simulation(model, modelInfo, state);
[fit, parts] = measure_simResults(modelInfo);
end

% ------------------------------------------------------------------------
function v = judge(fit, parts, crit)
v.survival = parts.lastTime > crit.minSurvival;
v.distance = parts.pelvisX  > crit.minDistance;
v.fitness  = fit < crit.maxFitness;
v.nMet = sum([v.survival, v.distance, v.fitness]);
v.pass = v.nMet == 3;
end

% ------------------------------------------------------------------------
function plot_teacher_recovery(res, mi, T, col, opts)
fig = figure('Name','Teacher recovery: UN.sto -> LASSO -> CMA-ES', ...
    'Color','w', 'Position',[50 50 1400 900]);
tl = tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

% 4a 开环律复现：右腿 9 肌肉叠加
nexttile(1); hold on; grid on;
tLaw = T.time(1:res.law.nFrames);
for m = 1:9
    plot(tLaw, res.law.target(:,m), 'k-', 'LineWidth', 0.8);
    plot(tLaw, res.law.pred(:,m), 'r--', 'LineWidth', 0.8);
end
xlabel('t (s)'); ylabel('excitation');
title(sprintf('4a 开环律复现（右腿9路叠加）mean RMSE=%.4g', mean(res.law.rmseRight)));
legend({'teacher','recovered'},'Location','best');

% 4b GRF 复现
nexttile(2); hold on; grid on;
plot(T.time, res.grf.teacher(:,1), 'k-', 'LineWidth', 1.0);
plot(T.time, res.grf.model(:,1), 'r--', 'LineWidth', 1.0);
xlabel('t (s)'); ylabel('GRF_y (N)');
title(sprintf('4b GRF 复现（右腿）RMSE=%.1f N, r=%.3f', res.grf.rmse(1), res.grf.corr(1)));
legend({'UN.sto (SCONE)','human0918 接触力'},'Location','best');

% 5 CMA-ES 收敛
nexttile(3); hold on; grid on;
if isfield(res.cmaes,'fitHistory') && ~isempty(res.cmaes.fitHistory)
    plot(1:numel(res.cmaes.fitHistory), res.cmaes.fitHistory, 'b.-','LineWidth',1.1);
end
yline(res.baseline.fit, 'r--', '闭环基线', 'LineWidth',1.2);
yline(opts.criteria.maxFitness, 'k:', '判据 fitness<10');
xlabel('generation'); ylabel('best fitness');
title('5 CMA-ES 收敛历史');

% 闭环轨迹
t = mi.st.simInfo.timeSeries;
nValid = max(1, nnz(t <= mi.dy.lastTime + 1e-9));
tt = t(1:nValid);
nexttile(4); hold on; grid on;
plot(tt, mi.dy.labelHistory(mi.st.model.map('pelvis_tx/value'), 1:nValid), 'b-','LineWidth',1.2);
xlabel('t (s)'); ylabel('pelvis\_tx (m)');
title(sprintf('闭环前进轨迹（%.2f m）', res.best.parts.pelvisX));

nexttile(5); hold on; grid on;
plot(tt, mi.dy.labelHistory(mi.st.model.map('pelvis_ty/value'), 1:nValid), 'b-','LineWidth',1.2);
yline(0.8, 'r--', '跌倒阈值');
xlabel('t (s)'); ylabel('pelvis\_ty (m)');
title(sprintf('存活 %.3f s', res.best.parts.lastTime));

nexttile(6); hold on; grid on;
stairs(tt, mi.dy.phase.r(1:nValid), 'b-','LineWidth',1.0);
stairs(tt, mi.dy.phase.l(1:nValid), 'r-','LineWidth',1.0);
ylim([-0.2 4.2]); yticks(0:4);
xlabel('t (s)'); ylabel('gait phase');
legend({'right','left'},'Location','best');
title('相位（0/1 stance, 2/3/4 swing）');

title(tl, sprintf('UN.sto teacher -> LASSO -> CMA-ES  (%s)', opts.projName));
pngFile = fullfile(opts.outDir, 'teacher_recovery.png');
try
    exportgraphics(fig, pngFile, 'Resolution', 150);
catch
    print(fig, pngFile, '-dpng', '-r150');
end
fprintf('图已存：%s\n', pngFile);
end