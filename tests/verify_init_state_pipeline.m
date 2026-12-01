function verify_init_state_pipeline(trialDir, mode, ctrlFile)
%VERIFY_INIT_STATE_PIPELINE  Self-check for the per-experiment initial-state
%   pipeline (write_init_state_sto -> lasso.initStatePath -> prepare_fresh_start).
%
%   verify_init_state_pipeline(trialDir, 'pack')   % pack + column/value checks
%   verify_init_state_pipeline(trialDir, 'check')  % loader + prepare_fresh_start
%                                                  % + second-group contrast
%   verify_init_state_pipeline(trialDir, 'check', ctrlFile)  % specific controller
%
%   trialDir defaults to experiments/data/SQR_walking.  'pack' requires the
%   trial's lasso/moco_lasso_dataset.mat (run build_lasso_dataset first);
%   'check' requires lasso/lasso_controller.mat (run identify_lasso_controller).

if nargin < 1 || isempty(trialDir)
    trialDir = fullfile('experiments', 'data', 'SQR_walking');
end
if nargin < 2 || isempty(mode), mode = 'check'; end

here = fileparts(mfilename('fullpath'));
repoRoot = fileparts(here);
cd(repoRoot);
addpath(genpath('functions'), genpath('model'), genpath('assets'));
addpath(fullfile(repoRoot, 'pipelines/lasso'));

p = trial_paths(trialDir);
dsMat = fullfile(p.lassoOut, 'moco_lasso_dataset.mat');
S = load(dsMat, 'ds');
ds = S.ds;

dofNames = {'pelvis_tilt','pelvis_tx','pelvis_ty', ...
            'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
            'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};
soCoordNames = {'hip_flexion_r','knee_extension_r','ankle_dorsiflexion_r', ...
                'hip_flexion_l','knee_extension_l','ankle_dorsiflexion_l'};

switch mode
case 'pack'
    %% [1] experiment name must be auto-derived
    assert(strcmp(ds.meta.experimentName, p.name), ...
        'ds.meta.experimentName (%s) != basename(trialDir) (%s).', ...
        ds.meta.experimentName, p.name);
    fprintf('[1] experimentName auto-derived: %s\n', p.name);

    %% [2] pack the first frame
    stoPath = fullfile(p.lassoOut, [p.name '_init_state.sto']);
    write_init_state_sto(stoPath, ds);

    %% [3] read back and check completeness / values
    fid = fopen(stoPath, 'r');
    for k = 1:6, fgetl(fid); end
    headerLine = fgetl(fid);
    dataLine = str2double(strsplit(fgetl(fid), '\t'));
    fclose(fid);
    colNames = strsplit(headerLine, '\t');
    colMap = containers.Map('KeyType', 'char', 'ValueType', 'int32');
    for i = 1:numel(colNames), colMap(colNames{i}) = i; end

    required = {'time'};
    for j = 1:numel(dofNames)
        required{end+1} = dofNames{j};          %#ok<AGROW>
        required{end+1} = [dofNames{j} '_u'];   %#ok<AGROW>
    end
    for c = 1:numel(soCoordNames)
        required{end+1} = [soCoordNames{c} '.moment']; %#ok<AGROW>
    end
    required = [required, {'knee_r.torque', 'knee_l.torque', ...
        'leg1_r.state', 'leg0_l.state'}];
    for i = 1:numel(ds.muscleNames)
        nm = ds.muscleNames{i};
        required = [required, {[nm '.activation'], [nm '.fiber_length'], ...
            [nm '.excitation'], [nm '.fiber_length_norm'], [nm '.mtu_force_norm']}]; %#ok<AGROW>
    end
    missing = required(~isKey(colMap, required));
    assert(isempty(missing), 'Missing columns: %s', strjoin(missing, ', '));
    assert(all(isfinite(dataLine)), 'Non-finite values in packed sto.');
    fprintf('[3] all %d required columns present and finite (%d total columns)\n', ...
        numel(required), numel(colNames));

    for j = 1:numel(dofNames)
        c = find(strcmp(ds.qNames, dofNames{j}), 1);
        assert(abs(dataLine(colMap(dofNames{j})) - ds.q(1, c)) < 1e-8, ...
            'q mismatch for %s', dofNames{j});
        assert(abs(dataLine(colMap([dofNames{j} '_u'])) - ds.qdot(1, c)) < 1e-8, ...
            'u mismatch for %s', dofNames{j});
    end
    fprintf('[3] kinematics match ds first frame (t=%.4f s)\n', ds.time(1));
    fprintf('PACK OK (%s)\n', p.name);

case 'check'
    stoPath = fullfile(p.lassoOut, [p.name '_init_state.sto']);
    motionData = fullfile(p.lassoOut, 'lasso_controller.mat');
    if nargin >= 3 && ~isempty(ctrlFile)
        motionData = ctrlFile;
    end

    %% [4] loader returns initStatePath
    [~, ~, ~, initStatePath] = load_lasso_reflex_controller(motionData);
    assert(~isempty(initStatePath), 'lasso.initStatePath is empty.');
    assert(strcmp(initStatePath, stoPath), 'initStatePath mismatch: %s', initStatePath);
    fprintf('[4] loader initStatePath OK: %s\n', initStatePath);

    %% [5] prepare_fresh_start reads the per-experiment state, NOT UN.sto
    s = prepare_fresh_start('human0918', motionData);
    assert(strcmp(s.initStatePath, stoPath), 'prepare_fresh_start used wrong sto.');
    for j = 1:numel(dofNames)
        c = find(strcmp(ds.qNames, dofNames{j}), 1);
        assert(abs(s.initPose(2*j-1) - ds.q(1, c)) < 1e-8, ...
            'initPose q mismatch for %s', dofNames{j});
        assert(abs(s.initPose(2*j) - ds.qdot(1, c)) < 1e-8, ...
            'initPose u mismatch for %s', dofNames{j});
    end
    assert(all(isfinite(s.a_opt)) && ~isempty(s.a_opt), 'a_opt invalid.');
    fprintf('[5] prepare_fresh_start initPose == ds first frame; a_opt range [%.3f, %.3f]\n', ...
        min(s.a_opt), max(s.a_opt));

    % prove it is NOT the UN.sto first frame
    fid = fopen(fullfile(repoRoot, 'tests', 'fixtures', 'UN.sto'), 'r');
    for k = 1:6, fgetl(fid); end
    hdr = fgetl(fid);
    unLine = str2double(strsplit(fgetl(fid), '\t'));
    fclose(fid);
    unNames = strsplit(hdr, '\t');
    unMap = containers.Map('KeyType', 'char', 'ValueType', 'int32');
    for i = 1:numel(unNames), unMap(unNames{i}) = i; end
    unPose = zeros(18, 1);
    for j = 1:numel(dofNames)
        unPose(2*j-1) = unLine(unMap(dofNames{j}));
        unPose(2*j)   = unLine(unMap([dofNames{j} '_u']));
    end
    dUN = max(abs(s.initPose - unPose));
    assert(dUN > 1e-3, 'initPose suspiciously equals UN.sto first frame.');
    fprintf('[5] max|initPose - UN.sto frame| = %.4f  (different source confirmed)\n', dUN);

    %% [6] second (synthetic) group must read its OWN initial state
    ds2 = ds;
    cHip = find(strcmp(ds2.qNames, 'hip_flexion_r'), 1);
    ds2.q(:, cHip) = ds2.q(:, cHip) + 0.05;
    tmpDir = tempdir;
    sto2 = fullfile(tmpDir, 'SYNTH_verify_init_state.sto');
    write_init_state_sto(sto2, ds2);
    L = load(motionData, 'lasso');
    lasso2 = L.lasso;
    lasso2.initStatePath = sto2;
    mat2 = fullfile(tmpDir, 'lasso_controller_SYNTH_verify.mat');
    save(mat2, 'lasso2');
    s2 = prepare_fresh_start('human0918', mat2);
    assert(abs(s2.initPose(7) - (s.initPose(7) + 0.05)) < 1e-8, ...
        'Second group did not read its own initial state.');
    fprintf('[6] second group reads its own sto: hip_flexion_r shifted by +0.05 rad OK\n');
    delete(sto2); delete(mat2);

    fprintf('CHECK OK (%s) — pipeline closed loop verified.\n', p.name);

otherwise
    error('Unknown mode: %s (use ''pack'' or ''check'').', mode);
end
end