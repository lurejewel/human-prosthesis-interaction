# 人体行走的预测性前向仿真
*基于 CMA-ES 优化的反射型肌骨模型*

[English](README.md) | **简体中文**

## 概述

本仓库提供一个用于人体行走的预测性、无需实验数据的前向动力学仿真框架。
下肢肌骨模型由肌肉反射控制器驱动，其参数通过协方差矩阵自适应进化策略
（CMA-ES）调优。不需要动作捕捉数据，也不需要预设的关节轨迹。

**当前控制器（v2.1）** —— 反射控制器是一个**由 LASSO 得到的稀疏线性相位
控制器**，每个步态相位（或相位组）使用一个学到的 20 × 9 系数矩阵。LASSO
控制器由实验数据初始化，然后在正向动力学回路内由 CMA-ES 进一步精调。

> **旧版（v1.0）：** 早期版本使用的是一个手工设计的生理学控制器，含 28 个
> 可优化参数。它已被**完全弃用** —— 参数定义文件
> （`DEPRECATED_muscle_reflex_param_defs.m`）与 `cal_muscle_excitation.m`
> 中的旧版 excitation 代码仅作参考保留，已不再可用。

> **同样已弃用（加 `DEPRECATED_` 前缀重命名，仅作参考）：**
> `DEPRECATED_run_B30_outer.py` —— 早期的 30 s B30 外环驱动，已被
> `run_B30_continue.py` 取代；它存在已知的共享分段竞争问题，因为并行的分块
> 求解共用 `pipelines/moco/outputs/segments/`（见
> [`docs/30s_continuation_runbook.md`](docs/30s_continuation_runbook.md)）；
> `functions/utils/DEPRECATED_determine_gait_phase_from_motion.m` —— 使用已废弃的
> 3 参数 `cal_gait_phase` 接口，且缺少 `subject01` 资产；
> `functions/utils/DEPRECATED_read_trc_file.m` —— 旧版 `.trc` 可视化，缺少资产。
> 这些都不是当前活跃管线的一部分。
> 旧的 `UN.sto` / SCONE 辨识路径（`Adaptive_LASSO_StanceSwing.m`）已在 v3.0
> **移除**；`UN.sto` 仅作为测试 fixture 保留（`tests/fixtures/UN.sto`）。
> 实测数据的 MocoInverse 管线是唯一的辨识前端。

---

## 关键组件

| 模块 | 说明 |
|--------|-------------|
| **肌骨模型** | 9 自由度（下肢 + 骨盆），18 块 Hill 型肌肉（每腿 9 块）。通过 OpenSim 做正向动力学仿真。支持的模型：`human0918`（18 块肌肉，当前使用）。 |
| **静态优化** | 迭代 QP 求解器由首帧运动学与关节力矩求出符合生理的初始肌肉激活，取代统一的 0.05 默认值。 |
| **步态相位检测** | 实时逐腿相位识别（5 个相位：Early Stance、Late Stance、Liftoff、Swing、Landing）。 |
| **肌肉反射控制器** | LASSO 稀疏线性逐相位模型，可选**分组格式**（v2）：共享同一控制器的相位引用同一套 `beta`/`bias`/`mask`，消除参数重复。旧版手工控制器已弃用。 |
| **结构辨识（稳定性）** | K 个随机种子 × run 级 bootstrap → 逐条目入选频率 π → 共识 0-1 mask（多数投票）→ 在全量数据上冻结 mask 重拟合。0-1 图对 CMA-ES 是硬冻结的，系数只是初值。见 [`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md)。 |
| **优化（IPOP-CMA-ES）** | 重启策略，重启前先做软性 sigma 提升；重启时种群规模翻倍。在所有可用核心上并行。可通过 `rngSeed` + `threefry` 复现。 |
| **适应度评估** | 多目标：步态完整度、速度跟踪、关节过伸（膝 + 踝）、GRF 上限、代谢消耗。每一项在构造上都是非负的：消耗项（运输成本）对**任何**正向位移都保持原表达式 `metabolic/(mass*distance)`，仅当净位移 ≤ 0 时才回退到 0.5 m 的距离，因此摔倒或后退永远不会变成负成本。`measure_simResults` 还返回逐项分解，并在任一项为负时报警。 |
| **检查点 / 续跑** | 每 10 代保存一次全状态检查点。崩溃或有意停止后，设 `resumeFromCheckpoint = true` 即可续跑。 |

---

## 代码结构

```
.
├── main.m   % 主入口：设置 trialDir，运行 CMA-ES
├── assets/                                         % Marker 集、IK/ID 数据、肌肉 CSV
├── model/                                          % OpenSim .osim 模型 + 几何
│   ├── human0918.osim                              %   18 肌肉预测模型（当前使用）
│   └── ...                                         %   旧版 / 假肢变体
├── functions/
│   ├── core/          % 仿真管线、CMA-ES、控制器、SO、适应度
│   └── utils/         % I/O 辅助、检查点、向量转换
├── pipelines/                                      % 共享管线代码（所有阶段）
│   ├── preprocess/    % GRF/IK/sEMG 滤波母版 + setup_group_pipeline.py
│   ├── moco/          % MocoInverse 求解器 (moco_inverse.py) + B-form 外环
│   └── lasso/         % trial_paths.m, build_lasso_dataset.m,
│                      % identify_lasso_controller.m, identify_lasso_stability.m,
│                      % run_lasso_pipeline.m, 拟合辅助, write_init_state_sto.m
├── experiments/<TRIAL>/                       % 自包含实验组
│   ├── (原始 .trc/.mot/.csv, *_simbody.osim, 拷贝的管线脚本)
│   ├── steady_state_summary.json                   %   分析窗口
│   ├── moco_outputs/                               %   Moco 解, ik_radians, grf_window
│   ├── lasso/                                      %   数据集, 控制器, <TRIAL>_init_state.sto
│   └── sim/                                        %   CMA-ES 检查点, opt_result
├── results/                                        % 旧版归档（重构前的输出）
├── tests/                                          % 单元与验证测试；fixtures/UN.sto
├── docs/                                           % 格式规范
└── README.md
```

**实验名从不硬编码**：`trial_paths.m`（MATLAB）与 `trial_paths.py`（Python）
都从 `basename(trialDir)` 派生。切换实验组只需改 demo / 管线调用里的
`trialDir`。

---

## 环境要求

| 软件 | 版本 / 备注 |
|----------|-----------------|
| **MATLAB** | 推荐 R2024b |
| Parallel Computing Toolbox | `parfor` 需要 |
| Optimization Toolbox | `quadprog`（迭代静态优化）需要 |
| **OpenSim** | 4.0 及以上，需配置好 MATLAB API |

> **OpenSim-MATLAB 接口**
> 配置 OpenSim-MATLAB 接口的说明见：
> https://opensimconfluence.atlassian.net/wiki/spaces/OpenSim/pages/53089380/Scripting+with+Matlab
> 配置成功后，OpenSim 类（如 `org.opensim.modeling.*`）应能直接在 MATLAB 中访问。

---

## 如何运行

### 1. 完整优化（IPOP-CMA-ES）

```matlab
main
```

全新启动时，脚本会：
1. 从 `UN.sto`（首帧）读取初始运动学与关节力矩。
2. 运行**迭代静态优化**，通过凸 QP 求出符合生理的初始肌肉激活（`a_opt`）。
3. 初始化 LASSO 控制器与 CMA-ES。
4. 迭代直到满足停滞判据，每次粒子重置时注入 `a_opt`。

结果每 10 代自动存一次检查点，完成后保存到 `results/opt_result_*.mat`。
设 `resumeFromCheckpoint = true` 可从最近一次快照（`results/checkpoint.mat`）
重启。检查点保存了 CMA-ES 的完整内部状态、循环簿记和所有不可变配置 ——
续跑是完全透明的。

### 2. 单参数快速测试

```matlab
test_single_parameter
```

加载此前保存的 `result.bestPara`，运行**一次**正向仿真（带静态优化初始激活），
打印适应度分解（完整度 / 速度 / 膝 / 踝 / GRF / 消耗），并显示诊断图
（关节角、骨盆轨迹、步态相位、肌肉 excitation、GRF、关节力矩、按步态周期
归一化的图）。可选播放步态的 3D 可视化。

轻量替代（不出图、不出 3D，只给适应度各分项）：

```matlab
tests/evaluate_opt_result_fitness
```

### 3. 静态优化验证（独立运行）

```matlab
test_static_optimization_validation
```

把 QP 求出的初始肌肉激活与 UN.sto 参考值对比：散点图、分组柱状图、关节力矩
重建、收敛历史。用于在不跑完整仿真管线的前提下独立验证静态优化设置。

### 4. 逆动力学与肌肉力矩验证

```matlab
test_inverse_dynamics_validation
test_muscle_moment_summation
```

验证 OpenSim 逆动力学管线，并确认各肌肉力矩求和后与参考仿真的净关节力矩一致。

### 5. LASSO 控制器往返测试

```matlab
test_lasso_reflex_controller
```

纯 MATLAB（不需要 OpenSim）测试 LASSO 控制器的装载/解包往返，覆盖旧版逐相位
与分组两种控制器格式。

### 6. MocoInverse → LASSO（实测 Vicon/GRF/sEMG 数据）

每个实验组是 `experiments/` 下的一个自包含 trial 文件夹（如 `SQR_walking`、
`JW_walking1p0`）。Moco 阶段产出 `<trial>/moco_outputs/` 之后，**一条**调用
即可跑 LASSO 阶段 —— 实验名是 `basename(trialDir)`，由 `trial_paths.m`
自动解析：

```matlab
addpath(genpath('pipelines'))
run_lasso_pipeline('experiments/JW_walking1p0')
% = build_lasso_dataset(trialDir)  ->  <trial>/lasso/moco_lasso_dataset.*
% + identify_lasso_controller(trialDir)
%     -> <trial>/lasso/lasso_controller.mat  (带 lasso.initStatePath)
%     -> <trial>/lasso/<TRIAL>_init_state.sto  (首帧, UN.sto 命名的列)
```

然后把 demo 里的 `trialDir` 设为同一文件夹并运行 CMA-ES；demo 会读取
`<trial>/lasso/lasso_controller.mat`，并把 checkpoint/opt_result 写到
`<trial>/sim/`。

20 个特征是同侧 9 块肌肉的归一化纤维长度 + 9 个归一化 MTU 力，再加上
`pelvis_tilt` 与 `pelvis_tilt_u`。髋 / 膝 / 踝的角度与角速度**刻意不**作为特征。

全量数据辨识使用逐肌肉/逐相位的膝点选择、beta 与 bias 的 `[-5,5]` 硬界限，
以及一个 `20×9` 的软惩罚矩阵 `Q`：自身长度/力反馈 = 1，其他肌肉反馈 = 2，
骨盆角度/角速度对髋部肌肉（`hamstrings`、`glut_max`、`iliopsoas`、`rect_fem`）
= 2，其余 = 10。`Q` 只影响结构选择，不影响最终的无惩罚重拟合。每个入选的增益
和 bias 都会被打印；`<trial>/lasso/lasso_sparsity_knee.png` 展示 Pareto 路径。

拟合有两处细节值得知道：

- **相位分组按 target 帧**。设计行 `j` 存的是原始帧 `j` 的特征和原始帧
  `j + delaySteps` 的 excitation，归组依据是 `state(j + delaySteps)`。这与
  SCONE 参考控制器一致——它在产生 excitation 的时刻求值
  `ConditionalController`，读的是 `delaySteps` 之前的传感器：
  `excitation(j+d) = f_group(state(j+d))(features(j))`。在线控制器用同一口径，
  因此拟合出的模型与实际运行的一致。
- **完全截断的（肌肉, 相位）格会被短接**。当某格的全部样本都落在地板 `c`
  或以下时，没有任何观测携带关于潜在 excitation 的信息，精确解是
  `beta = 0`、`bias = c`，此时限幅后的预测恒等于 `c`。

`build_lasso_dataset.m` 用 `human0918.osim`（预测模型，**不是**该 trial 的
`*_simbody.osim`）重建 `fiber_length_norm` / `mtu_force_norm`，从 GRF 重建
stance/swing，并清洗原始 excitation（Hampel 去尖峰 + 零相位低通）。Moco 解
必须包含 excitation；若缺失，接口会报错而不是自行重建。见
[`docs/MOCOINVERSE_LASSO_INTERFACE.md`](docs/MOCOINVERSE_LASSO_INTERFACE.md) 与
[`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md)。

### 7. 可选：多随机种子一致性结构辨识（stability selection）

```matlab
identify_lasso_stability('experiments/SQR_walking')                 % 多数共识
identify_lasso_stability('experiments/SQR_walking', struct('variant','kneerule'))
```

同一份实验数据、同一套辨识程序（超参不变），用 `nSeeds`（默认 20）个随机
种子对**步态片段 (run)** 做有放回重采样，各跑一次 adaptive LASSO，得到
K 个 20×9 的 0-1 结构。按逐条目入选频率 π 做**多数投票**得到共识 mask ——
"20 个种子里 13 个收敛到同一框架就选它"正是 π ≥ 0.5 的特例（13/20 > 0.5，
每个条目都被多数覆盖）。最后在**全量数据**上冻结 mask、只重新估计系数。

- 0-1 图是**硬约束**：`unpack_lasso_reflex_params` 每帧强制 `beta(~mask)=0`，
  CMA-ES 只能改有值条目的数值；
- 系数只是 CMA-ES 的 **initial guess**（real2sim gap 交给优化吸收）；
- 若最大一致簇占比低于 `minDominantFraction`（默认 0.6），说明这份数据
  没有唯一可辨识的结构，脚本会报警而不是硬选一个。

输出 `<trial>/lasso/lasso_controller_consensus.mat`（可直接作为 demo 的
`motionData`）与 `<trial>/lasso/lasso_stability_diagnostics.mat`（π、Jaccard、
聚类、每个种子的 mask……）。`variant='kneerule'` 复现旧 run_kneerule 预设
（stability 规则 + π≥0.7 + 逐肌肉组 Kneedle），输出文件名带 `_kneerule` 后缀。详见
[`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md)。

---

## 控制器模式

控制器类型由 `ModelInfo.read_muscleReflex_array` 自动检测：

| 模式 | 如何激活 | 可优化参数个数 |
|------|----------------|---------------------------|
| **LASSO 稀疏线性**（当前使用） | 设置 `reflexParamMap` 与 `reflexTemplate`（从 `results/lasso_controller_result.mat` 装载） | 可变 —— 各组 `nnz(mask{g}) + 9` 之和 |
| **旧版手工控制器**（已弃用） | 已不可用；代码仅作参考保留 | 28（固定） |

当前 `main.m` 走的是 LASSO 路径。

### LASSO 控制器：分组格式 vs 旧版格式

装载器支持两种 LASSO struct 格式：

| 格式 | 字段 | 说明 |
|--------|-------|-------------|
| **分组（v2）** ✅ 推荐 | `lasso.groups(g).beta/bias/mask/phases/label` | 控制器按**组**定义；共享同一控制器的相位引用同一套参数 —— 无重复 |
| **旧版（v1）** | `lasso.beta{p}`, `lasso.bias{p}`, `lasso.mask{p}` | 逐相位 cell 数组（`nPhases × 1`） |

分组模式下，`initPara` 只包含 `nGroups` 套参数。解包器在运行时把它们展开成
逐相位的 `beta`/`bias` cell。完整 `.mat` 文件规范见
[`docs/LASSO_CONTROLLER_FORMAT.md`](docs/LASSO_CONTROLLER_FORMAT.md)。

---

## 仿真与优化设置（可在 demo 中配置）

| 参数 | 默认值 | 备注 |
|-----------|---------|-------|
| 目标行走速度 | 1.0 m/s | |
| 仿真时长 | 10 s | |
| 积分步长 | 0.005 s | |
| 静态优化 (SO) 最大迭代 | 10 | 内层 QP 循环 |
| SO 收敛容差 | 1e-4 | 激活变化量的无穷范数 |
| SO 激活界限 | [0.01, 1.0] | |
| `sigma`（CMA-ES 初始步长） | 0.02 | |
| `rngSeed` | 2026 | 用 `threefry` 生成器保证可复现 |
| `softPatience` | 30 代 | 触发软性 sigma 提升（×2.0）前的停滞代数 |
| `patience` | 100 代 | 触发 IPOP 重启前的停滞代数 |
| `maxRestarts` | 3 | 硬停止前的 IPOP 重启次数 |
| `minImprovement` | 1e-12 | 记为"有改进"的最小适应度增量 |
| `gMax` | 2000 | 绝对代数上限 |
| 并行 worker | `feature('numcores')` | 自动检测 |

优化在以下情况终止：
- 连续 `softPatience` 代无适应度改进 → 施加一次**软性 sigma 提升**
  （×`sigmaBoostFactor`）。
- 若继续停滞到 `patience` 代 → 触发一次 **IPOP 重启**（种群翻倍，均值重置为
  历史最优）。
- `maxRestarts` 次 IPOP 重启后仍无改进，或达到 `gMax` 代时，优化停止。

---

## 输出文件

| 目录 | 文件模式 | 内容 |
|-----------|-------------|----------|
| `results/` | `opt_result_yyyy-mm-dd_HH-MM-SS.mat` | `result` struct：`bestFit`、`bestPara`、`fitHistory`、`timeHistory`、控制器元数据、`bestReflexParams` |
| `results/` | `checkpoint.mat` | 崩溃恢复用的完整 CMA-ES 状态 + 循环簿记（每 10 代覆盖） |
| `results/` | `lasso_controller_result.mat` | LASSO 控制器定义（demo 的输入） |
| `results/` | `lasso_controller_result_moco_consensus.mat` | 共识（stability）控制器；冻结的 0-1 图 + `identification`/`stability` 元数据 |
| `results/` | `lasso_stability_diagnostics.mat` | 各种子 mask、π、Jaccard/聚类、冻结 mask 重拟合 + 未冻结参考拟合 |
| `results/` | `lasso_stability_checkpoint.mat` | 多重种子辨识的续跑点 |
| `results/` | `lasso_stability_*.png` | 稳定性诊断图 |
| `results/` | `sim_result_*.sto` | 状态历史（可选，`simConfig.saveSTO = 1` 时） |
| `results/` | `opensim*.log` | OpenSim 运行日志 |

---

## 范围与局限

- 聚焦 **平地、稳态行走**，速度 1.0 m/s
- 初始运动学与关节力矩从 `UN.sto`（一次预先算好的 SCONE 参考仿真）读取；
  静态优化依赖该文件
- 反射参数是**左右对称**的（左右腿共用同一套控制器参数）
- 不包含上肢动力学
- LASSO 控制器需要一个预先拟合好的 `.mat` 文件；它**不会**在优化回路内
  执行 LASSO 回归
- 旧版手工反射控制器（v1.x）已**完全弃用**，不再可用
- 当前模型是 `human0918`（18 块肌肉，每腿 9 块）；`human0714`
  （14 块肌肉，每腿 7 块）保留用于旧版兼容

---

## 近期变更（v3.0）

v3.0 把框架重构为**多实验组、实测数据驱动**的管线：每组实验是自包含的
trial 文件夹（`experiments/<TRIAL>/`），组名由目录名自动派生；LASSO 辨识
加入 [−5,5] 硬界限与解剖学软先验；每组从自己的第一帧初值出发
（`initStatePath` 闭环）；入口更名为 `main.m`。完整 v2.0 → v3.0 变更见
[`CHANGELOG.md`](CHANGELOG.md)。

## 近期变更（v2.3）

v2.3 在 v2.2 的预测核心之上增加了一个**实验数据驱动的前端**。核心本身不变：
`human0918`（18 块肌肉，每腿 9 块）、26 特征分组 LASSO 控制器、IPOP-CMA-ES、
检查点/续跑。

- **MocoInverse 集成**（`pipelines/moco/`）：Python/OpenSim Moco 脚本现在能在
  实测 Vicon/GRF 数据上求解 MocoInverse，可选 sEMG 跟踪，并导出完整解
  （activation/excitation、残差/reserve 执行器）、摘要、IK/GRF 窗口与分段级
  诊断。关键脚本是 `moco_inverse.py`、`moco_env_check.py` 和
  `read_moco_results.m`。
- **带可调缩放因子的 sEMG 跟踪**：在原有 A-form `(u - g·e)²` 之外，新增了
  反向缩放的 B-form 控制跟踪目标 `(e - s·u)²`（其中 `g = 1/s`），由
  `MocoReverseScaledControlTrackingGoal` 插件实现。每块被跟踪的肌肉有自己
  的缩放 `s`，可以固定（`--emg-s-values`）、从先前解初始化，或由外层闭式循环
  更新（`s_i = Σ e_i u_i / Σ u_i²`，截断到 0.5–2）。这让 EMG 驱动的轨迹对
  EMG/activation 幅值不匹配不那么敏感，并提供了一个显式、可解释的缩放参数。
- **MocoInverse → LASSO 接口**：新的 `.m` 管线
  [`moco_inverse_to_lasso_dataset.m`](<pipelines/lasso/build_lasso_dataset.m>)
  把 Moco 结果 + IK + GRF 转成 SCONE 风格的 LASSO 数据集：
  - 要求 18 块肌肉都有完整的 excitation 与 activation（缺失通道会抛
    `MissingExcitation` / `MissingActivation`，而不是用 NaN 填充）；
  - 用 `human0918.osim` 与子步纤维长度积分重建 `fiber_length_norm` /
    `mtu_force_norm`；
  - 从 0.02·BW 的 GRF 加骨盆/跟骨 COM 重建与 `cal_gait_phase.m` 完全一致的
    0..4 相位（不用迟滞或百分比启发式）；
  - 用 Hampel 去尖峰 + 零相位低通清洗原始 excitation；
  - 写出 `moco_lasso_dataset.sto`、`moco_lasso_dataset.mat`、QC 图，以及
    接缝/无效样本的 `sampleWeight`。
- **新的 Moco 专用 LASSO 主程序**：
  [`Adaptive_LASSO_MocoInverse.m`](<pipelines/lasso/identify_lasso_controller.m>)
  用样本权重与 Huber IRLS（初始 OLS 与选择后重拟合都做）拟合逐相位 adaptive
  LASSO，并写出 `results/lasso_controller_result_moco.mat`。旧的
  `UN.sto → Adaptive_LASSO_StanceSwing.m` 路径未改动。
- **模型更新（2026-11）**：`human0918.osim` 所有肌肉的
  `max_isometric_force` 加倍，现在与 `SQR_simbody.osim` 一致。代码动态读取
  Fmax；归一化的 `lCEN` / `fATN` 特征在均匀 Fmax 缩放下不变，但绝对力量
  容量会改变正向动力学与静态优化。旧的检查点/优化结果不应续跑，CMA-ES
  需要重新调参。见
  [`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md)
  §14。
- **验证与文档**：新增
  [`test_moco_feature_reconstruction.m`](tests/test_moco_feature_reconstruction.m)
  用于纤维长度重建，以及
  [`docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md`](docs/MOCOINVERSE_TO_LASSO_WORKFLOW.md)
  和 [`docs/MOCOINVERSE_LASSO_INTERFACE.md`](docs/MOCOINVERSE_LASSO_INTERFACE.md)
  描述端到端流程、参数表与排错。

## 近期变更（v2.4）—— 多随机种子一致性结构辨识

v2.4 在 LASSO 前端增加稳定性选择（stability selection），解决"0-1 结构到底
可不可信"的问题。核心（`human0918`、26-feature grouped controller、
IPOP-CMA-ES、checkpoint/resume）不变。

- **新功能**：[`Adaptive_LASSO_MocoInverse_Stability.m`](<pipelines/lasso/identify_lasso_stability.m>)
  用 `nSeeds` 个随机种子对步态片段做 run-level bootstrap 重采样，各跑一次
  同一套 adaptive LASSO，按逐条目入选频率 π 做多数投票得到共识 0-1 结构，
  再在全量数据上冻结 mask 重拟合系数。输出
  `results/lasso_controller_result_moco_consensus.mat`。
- **稀疏度分析**：[`analyze_lasso_sparsity.m`](<pipelines/lasso/analyze_lasso_sparsity.m>)
  量化"多一个非零条目换来多少误差"（lambda path 边际收益 + π 阈值扫描 +
  `tolSelect` 扫描），并用 Kneedle 判据给出膝点：**λ path 膝点 = 2–3 项/肌肉**，
  **π 阈值膝点 = 175 参数（π≥0.70）**。结论：π≥0.7 的 stability 选择给出
  **175** 个参数（比 majority 的 247 少 29%，留出 RMSE +8.5%），见
  `results/lasso_sparsity_tradeoff.png` 与
  `results/lasso_controller_result_moco_consensus_pi70.mat`。
- **拟合效果可视化**：[`plot_lasso_fit_quality.m`](<pipelines/lasso/plot_lasso_fit_quality.m>)
  画出右腿 9 块肌肉的实测 vs 预测 excitation（全程 30 s、3 s 放大、逐肌肉 RMSE 柱状），
  175 与 247 参数的预测曲线肉眼几乎重合。另有
  [`plot_controller_fit_quality.m`](<pipelines/lasso/plot_controller_fit_quality.m>)：
  直接读取**任意** controller `.mat`（不需要 diagnostics 文件）重建预测并出同样三张图。
- **重采样对照**：[`compare_bootstrap_resampling.m`](<pipelines/lasso/compare_bootstrap_resampling.m>)
  证明 i.i.d. 重采样会把稳定性系统性夸大（Jaccard 0.67/0.75 vs run-level 0.53/0.59），
  但不改变 nnz。
- **重构**：`fit_adaptive_lasso_phase_model.m` 拆成
  [`load_lasso_design_matrices.m`](<pipelines/lasso/load_lasso_design_matrices.m>)
  + [`fit_adaptive_lasso_core.m`](<pipelines/lasso/fit_adaptive_lasso_core.m>)，
  原函数保留为薄 wrapper（签名、默认值、输出字段全部不变）。等价性由
  [`tests/check_lasso_refactor_equivalence.m`](tests/check_lasso_refactor_equivalence.m)
  用重构前基线逐项验证（容差 1e-12）。
- **`sgl_fit.m`**：每次求解的 summary 打印改为受 `opts.verbose` 控制
  （K×60 lambda 的集合运行不再刷屏；数值完全不变）。
- **测试**：[`tests/test_lasso_stability_identification.m`](tests/test_lasso_stability_identification.m)
  覆盖"13/20 就选它"的多数投票性质、π=0.5 tie-break、bootstrap 可复现性、
  合成数据的端到端结构不变量与 loader round-trip。
- **文档**：[`docs/LASSO_STABILITY_IDENTIFICATION.md`](docs/LASSO_STABILITY_IDENTIFICATION.md)
  （参考手册）、
  [`docs/STABILITY_IDENTIFICATION_EXPLAINED.md`](docs/STABILITY_IDENTIFICATION_EXPLAINED.md)
  （从零讲起：词汇、手算例子、每一步的输入输出、参数手册、FAQ），
  [`docs/LASSO_SPARSITY_ANALYSIS_ARCHIVE.md`](docs/LASSO_SPARSITY_ANALYSIS_ARCHIVE.md)
  （论文素材：稀疏度曲线、膝点、与 Meunier 1993 的关系），
  [`docs/REFLEX_CONTROLLER_INTERPRETATION.md`](docs/REFLEX_CONTROLLER_INTERPRETATION.md)
  （`y = Xβ + b` 的生理学解释：反馈通道 + CPG + 相位调制）。

## 计划中的扩展

- **左右肌肉独立的反射参数**
- **扩展肌骨模型**，增加肌肉执行器
- **人-假肢耦合模型**
- **更多运动任务**，不限于行走（坡道行走、跑步、上下台阶）

---

## 引用

若在研究中使用本代码，请引用对应论文：

> Jin W, Liu J, Zhang Q, et al. *Forward dynamics simulation of a simplified
> neuromuscular-skeletal-exoskeletal model based on the CMA-ES optimization
> algorithm: framework and case studies.* Multibody System Dynamics, 2024,
> 62(4): 525–558.

---

## 联系方式

Wei JIN — Peking University — wjin24@stu.pku.edu.cn
