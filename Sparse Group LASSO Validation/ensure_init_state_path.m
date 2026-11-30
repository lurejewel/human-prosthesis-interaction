function p = ensure_init_state_path()
%ENSURE_INIT_STATE_PATH  Return the per-experiment initial-state .sto path
%   for the CURRENT moco_dataset, packing it from the dataset's first frame
%   if the file does not exist yet.
%
%   p = ensure_init_state_path()
%
% Used by alternative controller producers (lasso_stability_from_design,
% make_knee_selection_controller) so that EVERY controller .mat carries an
% initStatePath field, keeping prepare_fresh_start.m closed-loop.  The main
% producer (Adaptive_LASSO_MocoInverse) always re-packs fresh instead.
%
% The experiment name comes from ds.meta.experimentName (set by
% moco_inverse_to_lasso_dataset.m); legacy datasets without it fall back to
% the dataset stem 'moco_lasso_dataset'.
%
% See also write_init_state_sto, moco_inverse_to_lasso_dataset.

here = fileparts(mfilename('fullpath'));
dsMat = fullfile(here, 'moco_dataset', 'moco_lasso_dataset.mat');
if ~isfile(dsMat)
    error('ensure_init_state_path:noDataset', ...
        'Dataset not found: %s. Run moco_inverse_to_lasso_dataset.m first.', dsMat);
end
S = load(dsMat, 'ds');
ds = S.ds;

expName = 'moco_lasso_dataset';
if isfield(ds.meta, 'experimentName') && ~isempty(ds.meta.experimentName)
    expName = ds.meta.experimentName;
end
p = fullfile(here, 'moco_dataset', [expName '_init_state.sto']);
if ~isfile(p)
    write_init_state_sto(p, ds);
end
end