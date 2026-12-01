function write_init_state_sto(outFile, ds)
%WRITE_INIT_STATE_STO  Pack the FIRST FRAME of the current LASSO analysis
%   window into a UN.sto-compatible initial-state file for the predictive
%   simulation (prepare_fresh_start.m).
%
%   write_init_state_sto(outFile, ds)
%
% Why
% ---
% prepare_fresh_start.m used to hard-read 'Sparse Group LASSO Validation\
%   UN.sto' (a SCONE simulation output).  Each Moco-based experiment group
%   (e.g. SQR_walking) has its own analysis window, so its t=0 state must
%   come from its OWN dataset, not from UN.sto.  This function writes that
%   per-experiment initial state, using the same column names as UN.sto.
%
% Scope of packed columns (agreed subset of UN.sto's 1209 columns)
% ----------------------------------------------------------------
%   time
%   9 DOF kinematics: <coord> and <coord>_u
%       (pelvis_tilt, pelvis_tx, pelvis_ty, hip/knee/ankle r+l)
%   6 net joint moments: <coord>.moment  (hip/knee/ankle r+l)
%   2 knee coordinate-limit torques: knee_r.torque, knee_l.torque
%   18 muscles x 5 state columns:
%       <muscle>.activation, .fiber_length, .excitation,
%       .fiber_length_norm, .mtu_force_norm
%   2 gait-phase labels: leg1_r.state, leg0_l.state
% SCONE-private diagnostics (RL/RF reflex signals, penalties, error.*,
% contact details, ...) cannot be derived from Moco data and are omitted.
%
% Dynamic consistency
% -------------------
% The snapshot is rebuilt with the PREDICTIVE model (ds.meta.modelFile,
% default human0918), exactly like init_infra / equilibrate_and_record_state:
%   set q/u by coordinate name -> set raw Moco activations by muscle name
%   -> equilibrateMuscles -> realizeDynamics.
% Therefore fiber lengths / forces are force-equilibrated, and
%   <coord>.moment = sum_i( moment_arm_i * FiberForceAlongTendon_i )
%                    + knee coordinate-limit torque (knee only),
% which matches UN.sto semantics: iterative_static_optimization subtracts
% tauLimit (knee_r/l.torque) and passive muscle moments from tauTarget, so
% tauTarget must contain active + passive muscle moments + limit torque.
% FiberForceAlongTendon already includes passive fiber force and pennation.
%
% Inputs
% ------
%   outFile - destination .sto path (per experiment, e.g.
%             lasso/SQR_walking_init_state.sto)
%   ds      - dataset struct from moco_lasso_dataset.mat (fields used:
%             time, q, qdot, qNames, rawActivation, rawExcitation,
%             muscleNames, phase.stateR/stateL, meta.modelFile)
%
% See also moco_inverse_to_lasso_dataset, Adaptive_LASSO_MocoInverse,
%          prepare_fresh_start, iterative_static_optimization.

%% ---- inputs -------------------------------------------------------------
if nargin < 2
    error('write_init_state_sto:badInput', 'outFile and ds are required.');
end
assert(isfield(ds, 'meta') && isfield(ds.meta, 'modelFile'), ...
    'write_init_state_sto:noModel', 'ds.meta.modelFile is required.');
modelFile = ds.meta.modelFile;
if ~isfile(modelFile)
    % Portability fallback: ds.meta may store an absolute path from another
    % machine (OneDrive-synced repo).  Resolve by file name under this
    % repo's model/ directory.
    here = fileparts(mfilename('fullpath'));
    repoRoot = fileparts(fileparts(here));
    [~, nm, ext] = fileparts(modelFile);
    alt = fullfile(repoRoot, 'model', [nm ext]);
    if isfile(alt)
        fprintf('[init-state] modelFile %s not found; using %s\n', modelFile, alt);
        modelFile = alt;
    end
end
assert(isfile(modelFile), 'Model file not found: %s', modelFile);

% Fixed DOF order — identical to prepare_fresh_start.m / UN.sto consumers.
dofNames = {'pelvis_tilt','pelvis_tx','pelvis_ty', ...
            'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
            'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};
soCoordNames = {'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
                'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};
nDof = numel(dofNames);
nSoCoords = numel(soCoordNames);

k = 1;  % FIRST FRAME of the analysis window
nMus = numel(ds.muscleNames);
assert(size(ds.rawActivation, 2) == nMus && size(ds.rawExcitation, 2) == nMus, ...
    'write_init_state_sto:badMuscles', ...
    'rawActivation/rawExcitation column count must match ds.muscleNames.');

%% ---- build the model state at the first frame ---------------------------
model = org.opensim.modeling.Model(modelFile);
state = model.initSystem();
coordSet = model.getCoordinateSet();

% kinematics by coordinate NAME (index order is model-layout dependent)
for j = 1:nDof
    c = find(strcmp(ds.qNames, dofNames{j}), 1);
    if isempty(c)
        error('write_init_state_sto:missingCoord', ...
            'Coordinate "%s" not found in ds.qNames.', dofNames{j});
    end
    coord = coordSet.get(dofNames{j});
    coord.setValue(state, ds.q(k, c));
    coord.setSpeedValue(state, ds.qdot(k, c));
end

% raw Moco activations (the physical state at that instant; NOT the
% cleaned/low-passed ds.activation, which is a fitting target only)
muscleHandles = cell(nMus, 1);
fopt = zeros(nMus, 1);
for i = 1:nMus
    muscleHandles{i} = org.opensim.modeling.Muscle.safeDownCast( ...
        model.getMuscles().get(ds.muscleNames{i}));
    muscleHandles{i}.setActivation(state, ds.rawActivation(k, i));
    fopt(i) = muscleHandles{i}.getMaxIsometricForce();
end
model.equilibrateMuscles(state);
model.realizeDynamics(state);

%% ---- muscle state columns ----------------------------------------------
musActivation = zeros(nMus, 1);
musFiberLen   = zeros(nMus, 1);
musLcen       = zeros(nMus, 1);
musFATN       = zeros(nMus, 1);
for i = 1:nMus
    musActivation(i) = muscleHandles{i}.getActivation(state);
    musFiberLen(i)   = muscleHandles{i}.getFiberLength(state);
    musLcen(i)       = muscleHandles{i}.getNormalizedFiberLength(state);
    musFATN(i)       = muscleHandles{i}.getFiberForceAlongTendon(state) / fopt(i);
end

%% ---- net joint moments (muscle moment summation + knee limit torque) ----
tauMuscle = zeros(nSoCoords, 1);
for c = 1:nSoCoords
    coord = coordSet.get(soCoordNames{c});
    for i = 1:nMus
        ma = muscleHandles{i}.computeMomentArm(state, coord);
        fT = muscleHandles{i}.getFiberForceAlongTendon(state);
        tauMuscle(c) = tauMuscle(c) + ma * fT;
    end
end

% knee coordinate-limit torques — same source as forward_simulation.m
% (simCache.frcKneeLimitR/L = ForceSet 'knee_lim_r' / 'knee_lim_l') and
% ModelInfo.update (getRecordValues(state).get(0)).
kneeLimR = org.opensim.modeling.CoordinateLimitForce.safeDownCast( ...
    model.getForceSet().get('knee_lim_r'));
kneeLimL = org.opensim.modeling.CoordinateLimitForce.safeDownCast( ...
    model.getForceSet().get('knee_lim_l'));
tauLimitR = kneeLimR.getRecordValues(state).get(0);
tauLimitL = kneeLimL.getRecordValues(state).get(0);

tauNet = tauMuscle;
tauNet(strcmp(soCoordNames, 'knee_extension_r')) = ...
    tauNet(strcmp(soCoordNames, 'knee_extension_r')) + tauLimitR;
tauNet(strcmp(soCoordNames, 'knee_extension_l')) = ...
    tauNet(strcmp(soCoordNames, 'knee_extension_l')) + tauLimitL;

%% ---- assemble columns (UN.sto names) ------------------------------------
labels = {'time'};
data   = ds.time(k);

for j = 1:nDof
    c = find(strcmp(ds.qNames, dofNames{j}), 1);
    labels{end+1} = dofNames{j};          data(end+1) = ds.q(k, c);    %#ok<AGROW>
    labels{end+1} = [dofNames{j} '_u'];   data(end+1) = ds.qdot(k, c); %#ok<AGROW>
end
for c = 1:nSoCoords
    labels{end+1} = [soCoordNames{c} '.moment']; %#ok<AGROW>
    data(end+1)   = tauNet(c);                   %#ok<AGROW>
end
labels{end+1} = 'knee_r.torque'; data(end+1) = tauLimitR; %#ok<AGROW>
labels{end+1} = 'knee_l.torque'; data(end+1) = tauLimitL; %#ok<AGROW>

for i = 1:nMus
    nm = ds.muscleNames{i};
    labels{end+1} = [nm '.activation'];        data(end+1) = musActivation(i);   %#ok<AGROW>
    labels{end+1} = [nm '.fiber_length'];      data(end+1) = musFiberLen(i);     %#ok<AGROW>
    labels{end+1} = [nm '.excitation'];        data(end+1) = ds.rawExcitation(k, i); %#ok<AGROW>
    labels{end+1} = [nm '.fiber_length_norm']; data(end+1) = musLcen(i);         %#ok<AGROW>
    labels{end+1} = [nm '.mtu_force_norm'];    data(end+1) = musFATN(i);         %#ok<AGROW>
end

labels{end+1} = 'leg1_r.state'; data(end+1) = ds.phase.stateR(k); %#ok<AGROW>
labels{end+1} = 'leg0_l.state'; data(end+1) = ds.phase.stateL(k); %#ok<AGROW>

nCol = numel(labels);
assert(numel(data) == nCol, 'write_init_state_sto:internal', ...
    'Column bookkeeping error: %d labels vs %d values.', nCol, numel(data));
assert(all(isfinite(data)), 'write_init_state_sto:nonFinite', ...
    'Packed initial state contains NaN/Inf.');

%% ---- write (standard OpenSim .sto header, same layout as UN.sto) --------
fid = fopen(outFile, 'w');
if fid < 0
    error('write_init_state_sto:cannotOpen', 'Cannot write %s.', outFile);
end
cleaner = onCleanup(@() fclose(fid));

fprintf(fid, 'Init state: first frame of LASSO window (t=%.4f s), model %s\n', ...
    ds.time(k), modelFile);
fprintf(fid, 'version=1\n');
fprintf(fid, 'nRows=1\n');
fprintf(fid, 'nColumns=%d\n', nCol);
fprintf(fid, 'inDegrees=no\n');
fprintf(fid, 'endheader\n');
fprintf(fid, '%s\n', strjoin(labels, '\t'));
fmt = ['%.10g', repmat('\t%.10g', 1, nCol - 1), '\n'];
fprintf(fid, fmt, data);

fprintf('[init-state] %s  (t=%.4f s, %d columns)\n', outFile, ds.time(k), nCol);
fprintf('[init-state] net moments (Nm): %s\n', mat2str(tauNet', 5));
fprintf('[init-state] knee limit torques (Nm): r=%.4g, l=%.4g\n', tauLimitR, tauLimitL);
end