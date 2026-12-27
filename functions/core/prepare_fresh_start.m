function s = prepare_fresh_start(projName, motionData, initStateFile)
% Name: prepare_fresh_start
% Description: Set up a fresh CMA-ES optimisation run for the muscle-reflex
%   predictive simulation.  Loads the LASSO controller from motionData,
%   reads initial kinematics and joint moments from the per-experiment
%   initial-state .sto recorded in that controller file (lasso.initStatePath,
%   packed by write_init_state_sto), runs iterative static optimisation to
%   obtain initial muscle activations (a_opt), and initialises the CMA-ES
%   optimiser.  Returns a single struct s with all fields needed by the main
%   optimisation loop.
%
% Input:
%   projName   - model base name (e.g. 'human0714')
%   motionData - path to the LASSO identification result .mat (this is the
%                former internal variable lassoFile, now an input), e.g.
%                'results/lasso_controller_result_moco.mat'.  Alternatives:
%                  ..._moco_consensus_knee.mat : knee rule, NO stability
%                      selection -> 84 parameters (held-out RMSE 0.030)
%                  ..._moco_consensus_pi70.mat : tolSelect + stability
%                      pi>=0.7 -> 175 parameters (held-out +8.5%)
%                  ..._moco_consensus.mat : majority consensus -> 247 params
%   initStateFile - (optional) initial-state .sto that overrides the
%                controller's own initStatePath.  Needed when the controller
%                was identified on a different model than the forward model.
%
% Output struct fields:
%   optCfg, simConfig, initPose, a_opt, modelStaticProp, ...
%   reflexParamMap, reflexTemplate, initPara, sigma, ...
%   optConfig, nWorkers, histLen, bestFits, computationLoad, ...
%   g, gAtRestartStart, lastImprovementGen, bestFitEver, ...
%   softBoostTriggered, restartCount, stop, lassoFile, initStatePath

if nargin < 2 || isempty(motionData)
    error('prepare_fresh_start:motionDataRequired', ...
        ['motionData (path to the LASSO identification result .mat) is ' ...
         'required, e.g. ''results/lasso_controller_result_moco.mat''.']);
end
if nargin < 3
    initStateFile = '';
end

%% ---- reproducibility configuration ----
optCfg.rngSeed         = 2027;
optCfg.softPatience    = 30; % 40;
optCfg.patience        = 100; % 150;
optCfg.maxRestarts     = 4; % 3;
optCfg.sigmaBoostFactor = 2.0;
optCfg.minImprovement  = 1e-12;
rng(optCfg.rngSeed, 'threefry');

%% ---- activate parallel computing ----
nWorkers = feature('numcores');
p = gcp('nocreate');
if isempty(p) || p.NumWorkers ~= nWorkers
    delete(p);
    parpool('local', nWorkers);
end

%% ---- simulation configuration ----
simConfig.endTime  = 10;
simConfig.stepTime = 0.005;
simConfig.saveSTO  = 1;
simConfig.speed    = 1.0;
simConfig.slope    = 0;

%% ---- LASSO linear-phase controller initialisation ----
% Structure (0-1 mask) and initial values for CMA-ES.  motionData is the
% renamed lassoFile input; the internal name is kept for checkpoint compat.
lassoFile = motionData;
[initPara, reflexParamMap, reflexTemplate, initStatePath] = ...
    load_lasso_reflex_controller(lassoFile);

%% ---- read initial kinematics and joint moments ----
% Per-experiment initial state packed by the LASSO identification
% (write_init_state_sto, first frame of that group's analysis window).
% initStateFile overrides it — required when the controller was identified
% on a different model than the forward model (see main.m).
if ~isempty(initStateFile)
    stoPath = initStateFile;
    fprintf('[init] initial state overridden: %s\n', stoPath);
elseif isempty(initStatePath)
    error('prepare_fresh_start:noInitStatePath', ...
        ['LASSO file "%s" has no initStatePath field. Re-run the LASSO ' ...
         'identification (Adaptive_LASSO_MocoInverse.m) to generate the ' ...
         'per-experiment initial state.'], lassoFile);
else
    stoPath = initStatePath;
end
assert(isfile(stoPath), 'Initial-state file not found: %s', stoPath);
fprintf('[init] reading initial state from %s\n', stoPath);

fid = fopen(stoPath, 'r');
for k = 1:6, fgetl(fid); end
headerLine = fgetl(fid);
dataLine   = str2double(strsplit(fgetl(fid), '\t'));
fclose(fid);
colNames = strsplit(headerLine, '\t');
colMap = containers.Map('KeyType', 'char', 'ValueType', 'int32');
for i = 1:numel(colNames), colMap(colNames{i}) = i; end

% 9 DOF (Q then U → 18 elements)
dofNames = {'pelvis_tilt','pelvis_tx','pelvis_ty', ...
            'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
            'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};
nDof = numel(dofNames);
initPose = zeros(2 * nDof, 1);
for j = 1:nDof
    initPose(2*j - 1) = dataLine(colMap(dofNames{j}));
    initPose(2*j)     = dataLine(colMap([dofNames{j} '_u']));
end

% Joint moments + knee limit torques for static optimisation
soCoordNames = {'hip_flexion_r', 'knee_extension_r', 'ankle_dorsiflexion_r', ...
                'hip_flexion_l', 'knee_extension_l', 'ankle_dorsiflexion_l'};
nSoCoords = numel(soCoordNames);
tauTarget = zeros(nSoCoords, 1);
for j = 1:nSoCoords
    tauTarget(j) = dataLine(colMap([soCoordNames{j} '.moment']));
end
tauLimit = zeros(nSoCoords, 1);
tauLimit(strcmp(soCoordNames, 'knee_extension_r')) = dataLine(colMap('knee_r.torque'));
tauLimit(strcmp(soCoordNames, 'knee_extension_l')) = dataLine(colMap('knee_l.torque'));

%% ---- model static properties ----
modelStaticProp = read_muscle_static_prop(projName, simConfig, initPose, dofNames);

%% ---- iterative static optimisation for initial muscle activations ----
fprintf('[%s] Running iterative static optimisation ...\n', char(datetime));
a_opt = iterative_static_optimization(projName, initPose, dofNames, ...
    tauTarget, tauLimit, soCoordNames);

%% ---- CMA-ES optimiser initialisation ----
sigma = 0.02;
optConfig = CMAES_optimization(initPara, sigma, nWorkers);
if ~isequal(initPara, optConfig.core.xmean)
    warning('prepare_fresh_start:boundedInitialParameters', ...
        'The legacy LASSO artifact exceeds [-5,5]; clipping the CMA-ES initial mean. Re-identify it with bounded LASSO.');
    initPara = optConfig.core.xmean;
end

%% ---- history arrays & loop bookkeeping ----
histLen = (optCfg.maxRestarts + 1) * (optCfg.patience + 50) + 200;
bestFits        = nan(histLen, 1);
computationLoad = nan(histLen, 1);

g                  = 0;
gAtRestartStart    = 0;
lastImprovementGen = 0;
bestFitEver        = inf;
softBoostTriggered = false;
restartCount       = 0;
stop               = false;

%% ---- assemble output struct ----
s.optCfg              = optCfg;
s.simConfig           = simConfig;
s.initPose            = initPose;
s.a_opt               = a_opt;
s.modelStaticProp     = modelStaticProp;
s.reflexParamMap      = reflexParamMap;
s.reflexTemplate      = reflexTemplate;
s.initPara            = initPara;
s.sigma               = sigma;
s.optConfig           = optConfig;
s.nWorkers            = nWorkers;
s.histLen             = histLen;
s.bestFits            = bestFits;
s.computationLoad     = computationLoad;
s.g                   = g;
s.gAtRestartStart     = gAtRestartStart;
s.lastImprovementGen  = lastImprovementGen;
s.bestFitEver         = bestFitEver;
s.softBoostTriggered  = softBoostTriggered;
s.restartCount        = restartCount;
s.stop                = stop;
s.lassoFile           = lassoFile;
s.initStatePath       = stoPath;
s.dofNames            = dofNames;

end
