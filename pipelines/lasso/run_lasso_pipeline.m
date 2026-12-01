function lasso = run_lasso_pipeline(trialDir, opts)
%RUN_LASSO_PIPELINE  One-call LASSO stage for a trial folder:
%   build_lasso_dataset -> identify_lasso_controller (which also packs the
%   per-experiment initial state).  Experiment name = basename(trialDir).
%
%   lasso = run_lasso_pipeline(trialDir)
%   lasso = run_lasso_pipeline(trialDir, opts)
%
%   Example:
%     run_lasso_pipeline('experiments/data/JW_walking1p0')
%
%   opts are forwarded to both stages (build_* uses the data-cleaning
%   fields, identify_* the fitting fields; see their help).
%
%   After this, run the predictive simulation demo with the same trialDir.
%
% See also build_lasso_dataset, identify_lasso_controller, trial_paths,
%          identify_lasso_stability.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));

ds = build_lasso_dataset(trialDir, opts); %#ok<NASGU>
lasso = identify_lasso_controller(trialDir, opts);

p = trial_paths(trialDir);
fprintf('\n=====================================================================\n');
fprintf(' [%s] LASSO pipeline complete.\n', p.name);
fprintf('   controller    : %s\n', fullfile(p.lassoOut, 'lasso_controller.mat'));
fprintf('   initial state : %s\n', lasso.initStatePath);
fprintf('   next          : demo_predictiveForwardSimulation_humanModel (trialDir = ''%s'')\n', p.trialDir);
fprintf('=====================================================================\n');
end