function p = trial_paths(trialDir, opts)
%TRIAL_PATHS  Resolve a self-contained trial folder (MATLAB mirror of
%   experiments/scripts/trial_paths.py).  The experiment name is ALWAYS
%   basename(trialDir) — never hard-coded.
%
%   p = trial_paths(trialDir)
%   p = trial_paths(trialDir, opts)   % explicit overrides, see below
%
% Expected trial layout (see setup_group_pipeline.py):
%   <trialDir>/
%     *_grf.mot / *_ik.mot / *_simbody.osim / steady_state_summary.json
%     moco_outputs/   MocoInverse solution, ik_radians.mot, grf_window_*.mot
%     lasso/          LASSO dataset / controller / init state   (created here)
%     sim/            CMA-ES checkpoint / opt_result            (created here)
%
% Output struct p:
%   name          experiment name = basename(trialDir)
%   trialDir      absolute trial folder
%   repoRoot      repository root (trialDir/../../..)
%   mocoOut       <trial>/moco_outputs
%   lassoOut      <trial>/lasso
%   simOut        <trial>/sim
%   solutionFile  Moco solution: unique *_final.sto, else
%                 moco_inverse_solution.sto; >1 *_final.sto requires
%                 opts.solutionFile (name inside mocoOut, or absolute path)
%   excitationFile / activationFile  optional separate signal files
%                 (moco_inverse_excitations/activations.sto when present)
%   ikFile        moco_outputs/ik_radians.mot
%   grfFile       unique grf_window_*.mot, else the one whose encoded
%                 window matches steady_state_summary.json; ambiguity
%                 requires opts.grfFile
%   window        [t0 t1] from steady_state_summary.json (analysis_window),
%                 [] when the json is absent
%   modelFile     predictive (feature) model, default
%                 <repoRoot>/model/human0918.osim — NOT the trial's
%                 *_simbody.osim (that is the Moco model)
%
% opts overrides (any subset): solutionFile, grfFile, ikFile, modelFile,
%   excitationFile, activationFile.  Relative names resolve inside mocoOut
%   (modelFile inside repoRoot/model).

if nargin < 2, opts = struct(); end
assert(isfolder(trialDir), 'trial_paths:notATrial', ...
    'Trial folder not found: %s', trialDir);
p.trialDir = trialDir;
[~, p.name] = fileparts(trialDir);
p.repoRoot = fullfile(trialDir, '..', '..', '..');
assert(isfolder(fullfile(p.repoRoot, 'model')), ...
    'trial_paths:badLayout', ...
    'Expected <repo>/experiments/data/<trial>; repo root not found from %s', trialDir);
p.mocoOut  = fullfile(trialDir, 'moco_outputs');
p.lassoOut = fullfile(trialDir, 'lasso');
p.simOut   = fullfile(trialDir, 'sim');
assert(isfolder(p.mocoOut), 'trial_paths:noMocoOutputs', ...
    '%s: moco_outputs/ not found. Run the Moco pipeline first.', p.name);

%% ---- analysis window (optional json) ------------------------------------
p.window = [];
jsonFile = fullfile(trialDir, 'steady_state_summary.json');
if isfile(jsonFile)
    js = jsondecode(fileread(jsonFile));
    if isfield(js, 'analysis_window')
        p.window = js.analysis_window(:)';
    end
end

%% ---- Moco solution -------------------------------------------------------
p.solutionFile = resolve_file(opts, 'solutionFile', p.mocoOut, '');
if isempty(p.solutionFile)
    finals = dir(fullfile(p.mocoOut, '*_final.sto'));
    finals = finals(~[finals.isdir]);
    if numel(finals) == 1
        p.solutionFile = fullfile(p.mocoOut, finals(1).name);
    elseif isempty(finals)
        cand = fullfile(p.mocoOut, 'moco_inverse_solution.sto');
        assert(isfile(cand), 'trial_paths:noSolution', ...
            '%s: no *_final.sto or moco_inverse_solution.sto in moco_outputs.', p.name);
        p.solutionFile = cand;
    else
        error('trial_paths:ambiguousSolution', ...
            '%s: %d *_final.sto candidates (%s). Set opts.solutionFile.', ...
            p.name, numel(finals), strjoin({finals.name}, ', '));
    end
end

%% ---- optional separate excitation / activation files ---------------------
p.excitationFile = resolve_file(opts, 'excitationFile', p.mocoOut, '');
if isempty(p.excitationFile)
    cand = fullfile(p.mocoOut, 'moco_inverse_excitations.sto');
    if isfile(cand), p.excitationFile = cand; end
end
p.activationFile = resolve_file(opts, 'activationFile', p.mocoOut, '');
if isempty(p.activationFile)
    cand = fullfile(p.mocoOut, 'moco_inverse_activations.sto');
    if isfile(cand), p.activationFile = cand; end
end

%% ---- IK ------------------------------------------------------------------
p.ikFile = resolve_file(opts, 'ikFile', p.mocoOut, 'ik_radians.mot');

%% ---- GRF window ----------------------------------------------------------
p.grfFile = resolve_file(opts, 'grfFile', p.mocoOut, '');
if isempty(p.grfFile)
    grfs = dir(fullfile(p.mocoOut, 'grf_window_*.mot'));
    grfs = grfs(~[grfs.isdir]);
    if numel(grfs) == 1
        p.grfFile = fullfile(p.mocoOut, grfs(1).name);
    elseif isempty(grfs)
        error('trial_paths:noGrf', '%s: no grf_window_*.mot in moco_outputs.', p.name);
    else
        % disambiguate by the window encoded in the file name:
        % grf_window_<t0>_<t1>.mot with 'p' standing in for '.'.
        % The GRF cut typically pads the analysis window by ~0.5 s each
        % side, so require CONTAINMENT of the json window; among containing
        % candidates pick the tightest span.
        match = '';
        bestSpan = inf;
        for i = 1:numel(grfs)
            tok = regexp(grfs(i).name, 'grf_window_([\dp]+)_([\dp]+)\.mot', 'tokens');
            if isempty(tok) || isempty(p.window), continue; end
            t0 = str2double(strrep(tok{1}{1}, 'p', '.'));
            t1 = str2double(strrep(tok{1}{2}, 'p', '.'));
            if t0 <= p.window(1) + 0.01 && t1 >= p.window(2) - 0.01
                if (t1 - t0) < bestSpan
                    bestSpan = t1 - t0;
                    match = fullfile(p.mocoOut, grfs(i).name);
                end
            end
        end
        if isempty(match)
            error('trial_paths:ambiguousGrf', ...
                '%s: %d grf_window files, none matches steady_state_summary.json window. Set opts.grfFile.', ...
                p.name, numel(grfs));
        end
        p.grfFile = match;
    end
end

%% ---- predictive (feature) model -----------------------------------------
p.modelFile = resolve_file(opts, 'modelFile', fullfile(p.repoRoot, 'model'), ...
    'human0918.osim');
assert(isfile(p.modelFile), 'trial_paths:noModel', ...
    'Feature model not found: %s', p.modelFile);
end

% ========================================================================
function out = resolve_file(opts, field, baseDir, defaultName)
% opts override (absolute, or relative to baseDir) > defaultName > ''
out = '';
if isfield(opts, field) && ~isempty(opts.(field))
    v = opts.(field);
    if isfile(v)
        out = v;
    else
        out = fullfile(baseDir, v);
    end
    assert(isfile(out), 'trial_paths:overrideNotFound', ...
        'opts.%s not found: %s', field, out);
elseif ~isempty(defaultName)
    cand = fullfile(baseDir, defaultName);
    if isfile(cand)
        out = cand;
    end
end
end