function opts = lasso_fit_default_options(options)
%LASSO_FIT_DEFAULT_OPTIONS  Shared option defaults for LASSO structure fitting.
%
%   opts = lasso_fit_default_options(options) fills every missing or empty
%   field of `options` with the defaults used by fit_adaptive_lasso_core.m.
%   A field explicitly set to [] is treated as missing (legacy behaviour of
%   the old local apply_defaults in fit_adaptive_lasso_phase_model.m).
%
%   Fields (defaults)
%   ----------------
%   gamma 1, epsilonOLS 1e-8, nzTol 1e-5
%   lambdaPathConfig.nLambda 60
%   lambdaPathConfig.lambdaMinRatio 1e-4
%   lambdaPathConfig.tolSelect 0.05  scalar, or 1 x nGroups (e.g. [0.05 0.20]
%   lambdaPathConfig.selectionMode 'tolSelect'  'tolSelect' | 'knee'
%   lambdaPathConfig.minSupport 1     knee mode: require support >= this
%   lambdaPathConfig.selectionMetric 'post_refit_train_censored_rmse'
%   c 0.01, rho 50, delaySteps 1, excitationThreshold 0.01
%   sampleWeight []            (all ones; length n or n+delaySteps)
%   robustInitIter 2, robustIter 2, huberDeltaFactor 1.345
%   parameterBounds [-5,5]   original-unit beta and intercept bounds
%   penaltyMatrix {}         20 x nMuscle matrix or per-group cell array
%   verbose true
%   groupLabels {'stance','swing'}, groupPhases {[0 1],[2 3 4]}
%   source 'MocoInverse', preprocessing struct()
%
%   Structure-identification extensions
%   -----------------------------------
%   storeLambdaPath   true    keep the full per-lambda beta paths inside fit
%   maskOverride      {}      {1 x nGroups} logical masks -> refit-only mode
%   suppressWarnings  false   silence the rank-deficiency warning
%   solverBackend     'fast'  'fast' (Gram-FISTA + active-set Newton refit +
%                              support cache) | 'legacy' (sgl_fit at tol 1e-10)
%   fastLassoTol      1e-8     'fast' LASSO FISTA relative-change tolerance
%   fastRefitTol      1e-10    'fast' Newton projected-gradient tolerance
%
%   The nested lambdaPathConfig is merged field-by-field: user overrides win,
%   missing sub-fields fall back to the defaults.  If the caller supplies
%   nLambda (or lambdaMinRatio) without an explicit alphaGrid, the grid is
%   regenerated from the new values, exactly as the legacy implementation did.

if nargin < 1 || isempty(options)
    options = struct();
end

defaults = struct();
defaults.gamma = 1;
defaults.epsilonOLS = 1e-8;
defaults.nzTol = 1e-5;
defaults.lambdaPathConfig = struct( ...
    'nLambda', 60, ...
    'lambdaMinRatio', 1e-4, ...
    'tolSelect', 0.05, ...
    'selectionMode', 'tolSelect', ...   % 'tolSelect' | 'knee'
    'minSupport', 1, ...                % knee mode: smallest admissible support
    'selectionMetric', 'post_refit_train_censored_rmse');
defaults.c = 0.01;
defaults.rho = 50;
defaults.delaySteps = 1;
defaults.excitationThreshold = 0.01;
defaults.sampleWeight = [];
defaults.robustInitIter = 2;
defaults.robustIter = 2;
defaults.huberDeltaFactor = 1.345;
defaults.parameterBounds = [-5, 5];
defaults.penaltyMatrix = {};
defaults.verbose = true;
defaults.groupLabels = {'stance', 'swing'};
defaults.groupPhases = {[0 1], [2 3 4]};
% Per-muscle group usage.  [] = every muscle uses every group (legacy and the
% current production layout).  Otherwise nMuscle x nGroups logical:
% assign(m,g) = false means muscle m is neither fitted on group g nor reads it
% at runtime, and the muscle's assigned groups must cover every gait state
% exactly once.  muscleGroupFallback is kept only for format compatibility and
% is ignored by the fitter.
defaults.muscleGroupAssign = [];
defaults.muscleGroupFallback = [];
% Adaptive-weight clipping: [] = keep 1/max(|beta_init|, eps)^gamma unclipped.
% [lo hi] = normalise the weights by their median, then clip to [lo hi].
defaults.adaptiveWeightClip = [];
% Ridge penalty for the initial (adaptive-weight) estimate; 0 = OLS/Huber.
defaults.ridgeInit = 0;
% Enforce K_L,self >= 0 for the length feedback of the muscle itself.
defaults.selfLengthNonneg = false;
defaults.source = 'MocoInverse';
defaults.preprocessing = struct();
defaults.storeLambdaPath = true;
defaults.maskOverride = {};
defaults.suppressWarnings = false;
defaults.solverBackend = 'fast';
defaults.fastLassoTol = 1e-8;
defaults.fastRefitTol = 1e-10;

fn = fieldnames(defaults);
opts = options;
for i = 1:numel(fn)
    if ~isfield(opts, fn{i}) || isempty(opts.(fn{i}))
        opts.(fn{i}) = defaults.(fn{i});
    end
end

bounds = opts.parameterBounds;
if ~isnumeric(bounds) || ~isequal(size(bounds), [1, 2]) || ...
        any(~isfinite(bounds)) || bounds(1) >= bounds(2)
    error('lasso_fit_default_options:BadParameterBounds', ...
        'options.parameterBounds must be a finite [lower, upper] pair.');
end

% Nested lambdaPathConfig: fill missing sub-fields, keep user overrides.
lpc = defaults.lambdaPathConfig;
userHasAlphaGrid = false;
if isfield(options, 'lambdaPathConfig') && isstruct(options.lambdaPathConfig)
    u = options.lambdaPathConfig;
    if isfield(u, 'alphaGrid') && ~isempty(u.alphaGrid)
        userHasAlphaGrid = true;
    end
    fn2 = fieldnames(u);
    for i = 1:numel(fn2)
        lpc.(fn2{i}) = u.(fn2{i});
    end
end
if ~userHasAlphaGrid
    lpc.alphaGrid = logspace(0, log10(lpc.lambdaMinRatio), lpc.nLambda).';
end
opts.lambdaPathConfig = lpc;

% maskOverride must be a (possibly empty) cell array of logical masks.
if ~iscell(opts.maskOverride)
    error('lasso_fit_default_options:BadMaskOverride', ...
        'options.maskOverride must be a cell array of logical masks.');
end

if ~(ischar(opts.solverBackend) || isstring(opts.solverBackend)) || ...
        ~any(strcmpi(char(opts.solverBackend), {'fast', 'legacy'}))
    error('lasso_fit_default_options:BadSolverBackend', ...
        'options.solverBackend must be ''fast'' or ''legacy'' (got "%s").', ...
        char(opts.solverBackend));
end
opts.solverBackend = lower(char(opts.solverBackend));
end
