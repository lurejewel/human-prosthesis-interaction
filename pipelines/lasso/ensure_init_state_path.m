function p = ensure_init_state_path(trialDir)
%ENSURE_INIT_STATE_PATH  Return the per-experiment initial-state .sto path
%   for a trial, packing it from the dataset's first frame if the file does
%   not exist yet.  Experiment name = basename(trialDir) (trial_paths.m).
%
%   p = ensure_init_state_path(trialDir)
%
% Used by alternative controller producers (lasso_stability_from_design,
% make_knee_selection_controller) so that EVERY controller .mat carries an
% initStatePath field, keeping prepare_fresh_start.m closed-loop.  The main
% producer (identify_lasso_controller) always re-packs fresh instead.
%
% See also write_init_state_sto, build_lasso_dataset, trial_paths.

tp = trial_paths(trialDir);
dsMat = fullfile(tp.lassoOut, 'moco_lasso_dataset.mat');
if ~isfile(dsMat)
    error('ensure_init_state_path:noDataset', ...
        'Dataset not found: %s. Run build_lasso_dataset first.', dsMat);
end
S = load(dsMat, 'ds');
ds = S.ds;

p = fullfile(tp.lassoOut, [tp.name '_init_state.sto']);
if ~isfile(p)
    write_init_state_sto(p, ds);
end
end