function [fit, lasso] = fit_adaptive_lasso_core(D, options)
%FIT_ADAPTIVE_LASSO_CORE  Per-phase adaptive LASSO on a prepared design system.
%
%   [fit, lasso] = fit_adaptive_lasso_core(D, options)
%
%   This is the fitting half of the original fit_adaptive_lasso_phase_model.m.
%   It takes an already loaded/preprocessed design system D (see
%   load_lasso_design_matrices.m) and runs, for every (muscle, phase group):
%
%       y_m(t) = X(t) * beta_{g,m} + b_{g,m} + noise
%
%   with the censored adaptive-LASSO pipeline:
%     1. weighted OLS (optionally Huber IRLS) on uncensored samples;
%     2. adaptive weights w_j = 1/max(|beta_OLS_j|, eps)^gamma;
%     3. column-scaled LASSO along a lambda path (sgl_fit);
%     4. post-selection refit at every lambda, pick by refit RMSE;
%     5. Huber IRLS on the selected support (de-biasing).
%
%   Two modes
%   ---------
%   mode = 'full'          (default) the complete pipeline above.
%   mode = 'mask_override' when options.maskOverride is a {1 x nGroups} cell
%                          of logical masks.  The lambda path is skipped and
%                          the coefficients are re-estimated on the FULL data
%                          with the support frozen to the supplied masks.  This
%                          is how the consensus structure of the multi-seed
%                          identification is turned into a controller.
%
%   Input D (as produced by load_lasso_design_matrices.m)
%   ----------------------------------------------------
%   .X, .X_std, .muX, .sX, .Y, .w, .phaseIdxMap, .muscleNames, .featureNames
%   .stoFile (optional)
%
%   Options: see lasso_fit_default_options.m.  Relevant here:
%     verbose, storeLambdaPath, maskOverride, suppressWarnings,
%     robustInitIter, robustIter, huberDeltaFactor, gamma, epsilonOLS, nzTol,
%     c, rho, lambdaPathConfig, groupLabels, groupPhases, source, preprocessing
%
%   Output fit
%   ----------
%   .Beta_refit / .Intercept_refit      final coefficients (original scale)
%   .YPred_refit / .RMSE_refit          per-muscle-phase prediction / error
%   .RMSE_refit_full                    weighted RMSE over all samples
%   .S                                  selected support per phase/muscle
%   .LambdaPath                         per-lambda diagnostics (mode 'full')
%   .mode                               'full' | 'mask_override'
%   plus the adaptive/OLS snapshots (empty in 'mask_override' mode).
%
%   Output lasso
%   ------------
%   grouped v2 controller: .groups(g).beta/bias/mask/phases/label plus
%   featureNames/muscleNames/source/preprocessing metadata.
%
%   See also load_lasso_design_matrices, fit_adaptive_lasso_phase_model.

if nargin < 2 || isempty(options)
    options = struct();
end
opts = lasso_fit_default_options(options);

%% ===== VALIDATE THE PREPARED SYSTEM ======================================
req = {'X', 'X_std', 'muX', 'sX', 'Y', 'w', 'phaseIdxMap', 'muscleNames'};
for i = 1:numel(req)
    if ~isfield(D, req{i})
        error('fit_adaptive_lasso_core:MissingField', ...
            'D.%s is required (see load_lasso_design_matrices).', req{i});
    end
end

X_orig    = D.X;
X_std     = D.X_std;
muX       = D.muX(:).';
sX        = D.sX(:).';
Y         = D.Y;
wAll      = D.w(:);
muscleNames = D.muscleNames;
nSamples  = size(X_std, 1);
p         = size(X_std, 2);
numTargets = size(Y, 2);

if numel(muscleNames) ~= numTargets
    error('fit_adaptive_lasso_core:MuscleCountMismatch', ...
        'D.muscleNames has %d entries but Y has %d columns.', ...
        numel(muscleNames), numTargets);
end
nMus = (p - 2) / 2;
if nMus < 1 || abs(nMus - round(nMus)) > 1e-12 || nMus ~= numTargets
    error('fit_adaptive_lasso_core:InvalidPredictorCount', ...
        'size(X,2) must satisfy p = 2*#mus + 2 with #mus = %d. Got p = %d.', ...
        numTargets, p);
end
if numel(wAll) ~= nSamples
    error('fit_adaptive_lasso_core:BadWeights', ...
        'D.w has %d entries, expected %d.', numel(wAll), nSamples);
end
if any(~isfinite(wAll)) || any(wAll < 0)
    error('fit_adaptive_lasso_core:BadWeights', ...
        'D.w must be finite and nonnegative.');
end

phaseNames = opts.groupLabels(:);
if numel(phaseNames) ~= numel(opts.groupPhases)
    error('fit_adaptive_lasso_core:BadGroups', ...
        'groupLabels (%d) and groupPhases (%d) must have the same length.', ...
        numel(phaseNames), numel(opts.groupPhases));
end

% ---- per-muscle group usage -------------------------------------------
% A muscle only uses the groups it is assigned to, and its assigned groups
% must cover every gait state exactly once, so each (muscle, state) resolves
% to exactly one group.  Groups themselves may overlap (e.g. a
% "swing + liftoff" group for the muscles that do not separate liftoff).
if isempty(opts.muscleGroupAssign)
    muscleGroupAssign = true(numTargets, numel(phaseNames));
else
    muscleGroupAssign = logical(opts.muscleGroupAssign);
    if ~isequal(size(muscleGroupAssign), [numTargets, numel(phaseNames)])
        error('fit_adaptive_lasso_core:BadGroupAssign', ...
            'muscleGroupAssign must be %d x %d.', numTargets, numel(phaseNames));
    end
end
muscleGroupFallback = zeros(numTargets, numel(phaseNames));  % format compatibility only
stateUniverse = unique([opts.groupPhases{:}]);
for m = 1:numTargets
    coverCount = zeros(size(stateUniverse));
    for g = 1:numel(phaseNames)
        if ~muscleGroupAssign(m, g), continue; end
        coverCount = coverCount + ismember(stateUniverse, opts.groupPhases{g});
    end
    if any(coverCount ~= 1)
        error('fit_adaptive_lasso_core:BadGroupCoverage', ...
            ['Muscle %s: its assigned groups must cover every state exactly ', ...
             'once (coverage = %s for states %s).'], muscleNames{m}, ...
            mat2str(coverCount), mat2str(stateUniverse));
    end
end

% ---- self-length feature index (non-negativity constraint) -------------
selfLengthIdx = zeros(numTargets, 1);
if opts.selfLengthNonneg
    if ~isfield(D, 'featureNames') || isempty(D.featureNames)
        error('fit_adaptive_lasso_core:NoFeatureNames', ...
            'selfLengthNonneg requires D.featureNames.');
    end
    for m = 1:numTargets
        nm = [muscleNames{m} '.fiber_length_norm'];
        idxSelf = find(strcmp(D.featureNames(:), nm), 1);
        if isempty(idxSelf)
            error('fit_adaptive_lasso_core:NoSelfLengthFeature', ...
                'Feature "%s" not found in D.featureNames.', nm);
        end
        selfLengthIdx(m) = idxSelf;
    end
end

nGroups = numel(opts.groupPhases);
maskOverride = opts.maskOverride;
useOverride = ~isempty(maskOverride);
if useOverride
    if numel(maskOverride) ~= nGroups
        error('fit_adaptive_lasso_core:BadMaskOverride', ...
            'options.maskOverride must have %d entries, got %d.', ...
            nGroups, numel(maskOverride));
    end
    for g = 1:nGroups
        if ~isequal(size(maskOverride{g}), [p, numTargets])
            error('fit_adaptive_lasso_core:BadMaskOverride', ...
                'options.maskOverride{%d} must be %d x %d, got %d x %d.', ...
                g, p, numTargets, size(maskOverride{g}, 1), size(maskOverride{g}, 2));
        end
        maskOverride{g} = logical(maskOverride{g});
    end
end

penaltyMatrix = opts.penaltyMatrix;
if isempty(penaltyMatrix)
    penaltyMatrix = repmat({ones(p, numTargets)}, 1, nGroups);
elseif isnumeric(penaltyMatrix)
    penaltyMatrix = repmat({penaltyMatrix}, 1, nGroups);
elseif ~iscell(penaltyMatrix) || numel(penaltyMatrix) ~= nGroups
    error('fit_adaptive_lasso_core:BadPenaltyMatrix', ...
        'penaltyMatrix must be a numeric matrix or one matrix per phase group.');
end
for g = 1:nGroups
    Q = penaltyMatrix{g};
    if ~isnumeric(Q) || ~isequal(size(Q), [p, numTargets]) || ...
            any(~isfinite(Q(:))) || any(Q(:) <= 0)
        error('fit_adaptive_lasso_core:BadPenaltyMatrix', ...
            'penaltyMatrix{%d} must be a finite, positive %d x %d matrix.', ...
            g, p, numTargets);
    end
    penaltyMatrix{g} = double(Q);  % normalize user input for solver arithmetic
end

if opts.suppressWarnings
    prevWarn = warning('off', 'fit_adaptive_lasso_phase_model:RankDeficient');
    warnCleanup = onCleanup(@() warning(prevWarn));
end

gamma = opts.gamma;
epsilon_ols = opts.epsilonOLS;
nzTol = opts.nzTol;
lambdaPathConfig = opts.lambdaPathConfig;
c = opts.c;
rho = opts.rho;
useFast = strcmp(opts.solverBackend, 'fast');

%% ===== STEP 2: OPTIMIZATION SETTINGS ====================================
optsCommon = struct();
optsCommon.maxIter = 20000;
optsCommon.tol = 1e-10;
optsCommon.verbose = false;
optsCommon.doWarmStart = false;
optsCommon.backtrackBeta = 0.5;
optsCommon.L0 = 1000;
optsCommon.tolCensor = 1e-12;
optsCommon.originalCenter = muX;
optsCommon.originalScale = sX;
optsCommon.parameterBounds = opts.parameterBounds;
optsCommon.fixedBeta = [];

%% ===== STEP 2B: PHASE INDICES (ALREADY ON THE TARGET GRID) ==============
% load_lasso_design_matrices already shifted the phase indices by delaySteps
% (so row j is grouped by state(j+delaySteps), matching the reference
% controller) and dropped out-of-range samples.  Here we only rebuild the
% boolean masks and check that the two groups stay disjoint.
grpIdx  = cell(numel(phaseNames), 1);
grpMask = cell(numel(phaseNames), 1);
if isfield(D, 'stateTarget') && ~isempty(D.stateTarget)
    stateT = double(D.stateTarget(:));
    if numel(stateT) ~= nSamples
        error('fit_adaptive_lasso_core:BadStateTarget', ...
            'D.stateTarget has %d entries, expected %d.', numel(stateT), nSamples);
    end
    covered = false(nSamples, 1);
    for g = 1:numel(phaseNames)
        grpMask{g} = ismember(stateT, opts.groupPhases{g});
        grpIdx{g}  = find(grpMask{g});
        covered = covered | grpMask{g};   % groups may overlap
    end
    if ~all(covered)
        error('fit_adaptive_lasso_core:PhaseGap', ...
            '%d design rows are not covered by any group.', nnz(~covered));
    end
    % legacy aliases used by the existing plots
    stanceMask = ismember(stateT, [0 1]);
    swingMask  = ismember(stateT, [2 3 4]);
    stanceIdx  = find(stanceMask);
    swingIdx   = find(swingMask);
else
    if numel(phaseNames) ~= 2 || ~all(isfield(D.phaseIdxMap, {'stance', 'swing'}))
        error('fit_adaptive_lasso_core:MissingStateTarget', ...
            ['D.stateTarget is required for %d groups; the legacy phaseIdxMap ', ...
             'only supports stance/swing.'], numel(phaseNames));
    end
    stanceIdx = D.phaseIdxMap.stance(:);
    swingIdx  = D.phaseIdxMap.swing(:);
    if any(stanceIdx < 1 | stanceIdx > nSamples) || ...
            any(swingIdx < 1 | swingIdx > nSamples)
        error('fit_adaptive_lasso_core:BadPhaseIndex', ...
            'Phase indices must lie in [1, %d].', nSamples);
    end
    stanceMask = false(nSamples, 1);
    stanceMask(stanceIdx) = true;
    swingMask = false(nSamples, 1);
    swingMask(swingIdx) = true;
    if any(stanceMask & swingMask)
        error('fit_adaptive_lasso_core:PhaseOverlap', ...
            'Stance and swing indices overlap.');
    end
    grpIdx{1} = stanceIdx; grpMask{1} = stanceMask;
    grpIdx{2} = swingIdx;  grpMask{2} = swingMask;
end

phaseIdxMap = struct();
for g = 1:numel(phaseNames)
    phaseIdxMap.(phaseNames{g}) = grpIdx{g};
end

%% ===== PRE-ALLOCATIONS ==================================================
beta_OLS = struct();
b_OLS = struct();
W = struct();
Beta_adaptive = struct();
Intercept_adaptive = struct();
YPred_adaptive = struct();
RMSE_adaptive = struct();
stats_ada = struct();
Support = struct();          % selected support (per phase, per muscle)
LambdaPath = struct();
Beta_refit = struct();
Intercept_refit = struct();
YPred_refit = struct();
RMSE_refit = struct();
stats_refit = struct();

for phaseIter = 1:numel(phaseNames)
    phaseName = phaseNames{phaseIter};
    beta_OLS.(phaseName) = zeros(p, numTargets);
    b_OLS.(phaseName) = zeros(numTargets, 1);
    W.(phaseName) = zeros(p, numTargets);

    Beta_adaptive.(phaseName) = zeros(p, numTargets);
    Intercept_adaptive.(phaseName) = zeros(numTargets, 1);
    YPred_adaptive.(phaseName) = cell(numTargets, 1);
    RMSE_adaptive.(phaseName) = zeros(numTargets, 1);
    stats_ada.(phaseName) = cell(numTargets, 1);
    Support.(phaseName) = cell(numTargets, 1);
    LambdaPath.(phaseName) = cell(numTargets, 1);

    Beta_refit.(phaseName) = zeros(p, numTargets);
    Intercept_refit.(phaseName) = zeros(numTargets, 1);
    YPred_refit.(phaseName) = cell(numTargets, 1);
    RMSE_refit.(phaseName) = zeros(numTargets, 1);
    stats_refit.(phaseName) = cell(numTargets, 1);
end

YPred_adaptive_full = nan(nSamples, numTargets);
YPred_refit_full = nan(nSamples, numTargets);

%% ===== STEP 3-6: OLS -> ADAPTIVE LASSO -> ROBUST REFIT ==================
% Outer loop: one fit per muscle (shared design matrix, different target).
% Inner loop: one fit per phase group (stance and swing obey different laws).
% Muscles cannot be pooled because the censored/uncensored split depends on y.
for m = 1:numTargets
    if opts.verbose
        fprintf('\n===== Fitting target muscle: %s (%d/%d) =====\n', ...
            muscleNames{m}, m, numTargets);
    end

    for phaseIter = 1:numel(phaseNames)
        phaseName = phaseNames{phaseIter};

        % tolSelect may be a scalar (same tolerance for every phase group) or
        % a 1 x nGroups vector (e.g. [0.05 0.20] to keep stance dense and make
        % swing sparser).  It is a property of the SELECTION RULE, not of the
        % lambda path itself: each (muscle, group) still gets its own lambda.
        if isscalar(lambdaPathConfig.tolSelect)
            tolSelThis = lambdaPathConfig.tolSelect;
        else
            if numel(lambdaPathConfig.tolSelect) ~= numel(phaseNames)
                error('fit_adaptive_lasso_core:BadTolSelect', ...
                    'lambdaPathConfig.tolSelect must be a scalar or a 1 x %d vector.', ...
                    numel(phaseNames));
            end
            tolSelThis = lambdaPathConfig.tolSelect(phaseIter);
        end

        % Lambda selection rule: 'tolSelect' (relative-RMSE tolerance) or
        % 'knee' (Kneedle knee of this muscle-group's own support/RMSE path).
        selMode = lower(lambdaPathConfig.selectionMode);
        if ~any(strcmp(selMode, {'tolselect', 'knee'}))
            error('fit_adaptive_lasso_core:BadSelectionMode', ...
                'lambdaPathConfig.selectionMode must be ''tolSelect'' or ''knee''.');
        end
        minSup = lambdaPathConfig.minSupport;
        if ~(isscalar(minSup) && minSup >= 1 && floor(minSup) == minSup)
            error('fit_adaptive_lasso_core:BadMinSupport', ...
                'lambdaPathConfig.minSupport must be an integer >= 1.');
        end

        if ~muscleGroupAssign(m, phaseIter)
            Support.(phaseName){m} = zeros(p, 1);
            LambdaPath.(phaseName){m} = struct('mode', 'unused', ...
                'selectedIdx', 0, 'selectedAlpha', 1, 'selectedLambda2', 0, ...
                'selectedSupport', zeros(p, 1), 'supportSize', 0, ...
                'minTrainErrorRefit', NaN, 'thresholdTrainErrorRefit', NaN, ...
                'selectedTrainErrorRefit', NaN, 'selectedTrainErrorAdaptive', NaN, ...
                'tolSelect', tolSelThis, ...
                'selectionMetric', lambdaPathConfig.selectionMetric, ...
                'selectionMode', selMode, 'minSupport', minSup);
            continue;
        end

        idx = grpIdx{phaseIter};

        % Per-muscle box bounds; the self-length gain may be forced non-negative.
        lowerVec = repmat(opts.parameterBounds(1), p, 1);
        upperVec = repmat(opts.parameterBounds(2), p, 1);
        if opts.selfLengthNonneg
            lowerVec(selfLengthIdx(m)) = 0;
        end
        optsCommon.betaLowerVec = lowerVec;
        optsCommon.betaUpperVec = upperVec;
        X_phase = X_std(idx, :);
        X_phase_orig = X_orig(idx, :);
        Y_phase = Y(idx, m);
        wPhase = wAll(idx);
        if sum(wPhase) <= 0
            error('fit_adaptive_lasso_core:NoValidSamples', ...
                'All samples are excluded for %s (%s).', ...
                muscleNames{m}, phaseName);
        end

        c_m = c;
        tolC = optsCommon.tolCensor;

        % Fully censored (muscle, group): every sample sits at or below the
        % floor, so no observation carries information about the latent
        % excitation.  The exact solution is beta = 0, bias = c, which makes
        % the clipped prediction identically c = y.  The lambda path has no
        % valid point here, so short-circuit instead of letting the selection
        % rule error out.
        if ~useOverride && ~any(Y_phase > c_m + tolC)
            if opts.verbose
                fprintf('[%s|%s] fully censored -> beta=0, bias=%.4g\n', ...
                    muscleNames{m}, phaseName, c_m);
            end
            nPh = numel(idx);
            predFlat = c_m * ones(nPh, 1);
            rmseFlat = weighted_rmse(Y_phase, predFlat, wPhase);
            beta_OLS.(phaseName)(:, m) = 0;
            b_OLS.(phaseName)(m) = c_m;
            W.(phaseName)(:, m) = ones(p, 1);
            Support.(phaseName){m} = zeros(p, 1);
            stats_ada.(phaseName){m} = struct('exitType', 'skipped_fully_censored', ...
                'iters', 0, 'converged', true, 'nnz', 0, 'lambda2', 0);
            stats_refit.(phaseName){m} = struct('exitType', 'skipped_fully_censored', ...
                'iters', 0, 'converged', true, 'nnz', 0, 'lambda2', 0, ...
                'c', c_m, 'rho', rho, 'Ucount', 0, 'Ccount', nPh);
            Beta_adaptive.(phaseName)(:, m) = 0;
            Intercept_adaptive.(phaseName)(m) = c_m;
            Beta_refit.(phaseName)(:, m) = 0;
            Intercept_refit.(phaseName)(m) = c_m;
            YPred_adaptive.(phaseName){m} = predFlat;
            YPred_refit.(phaseName){m} = predFlat;
            RMSE_adaptive.(phaseName)(m) = rmseFlat;
            RMSE_refit.(phaseName)(m) = rmseFlat;
            YPred_adaptive_full(idx, m) = predFlat;
            YPred_refit_full(idx, m) = predFlat;
            % Degenerate single-point path so downstream consumers
            % (summary print, plot_full_data_knee) keep working.
            LambdaPath.(phaseName){m} = struct( ...
                'mode', 'fully_censored', ...
                'selectedIdx', 1, 'selectedAlpha', 1, 'selectedLambda2', 0, ...
                'selectedSupport', zeros(p, 1), 'supportSize', 0, ...
                'supportPath', {{zeros(p, 1)}}, ...
                'alphaGrid', 1, 'lambdaGrid', 0, 'lambda2Max', 0, 'b0AtZero', c_m, ...
                'trainErrorAdaptive', rmseFlat, 'trainErrorRefit', rmseFlat, ...
                'minTrainErrorRefit', rmseFlat, ...
                'thresholdTrainErrorRefit', NaN, ...
                'selectedTrainErrorRefit', rmseFlat, ...
                'selectedTrainErrorAdaptive', rmseFlat, ...
                'tolSelect', tolSelThis, ...
                'selectionMetric', lambdaPathConfig.selectionMetric, ...
                'selectionMode', selMode, 'minSupport', 0);
            continue;
        end

        if useFast
            fastCtx = struct();
            fastCtx.Uidx = find(Y_phase > c_m + tolC);
            fastCtx.Cidx = find(Y_phase <= c_m + tolC);
            fastCtx.yU = Y_phase(fastCtx.Uidx);
            wUCtx = max(wPhase(fastCtx.Uidx), 0);
            wCCtx = max(wPhase(fastCtx.Cidx), 0);
            fastCtx.XU_a = [X_phase_orig(fastCtx.Uidx, :), ones(numel(fastCtx.Uidx), 1)];
            fastCtx.GU = (fastCtx.XU_a' .* wUCtx') * fastCtx.XU_a;
            fastCtx.hU = fastCtx.XU_a' * (wUCtx .* fastCtx.yU);
            fastCtx.constU = 0.5 * sum(wUCtx .* (fastCtx.yU.^2));
            fastCtx.XCa = [X_phase_orig(fastCtx.Cidx, :), ones(numel(fastCtx.Cidx), 1)];
            fastCtx.wC = wCCtx;
            fastCtx.lower = lowerVec;
            fastCtx.upper = upperVec;
            fastCtx.bLo = opts.parameterBounds(1);
            fastCtx.bHi = opts.parameterBounds(2);
            fastCtx.sXcol = sX(:);
            fastCtx.muXrow = muX(:).';
            fastCtx.c = c_m;
            fastCtx.rho = rho;
            fastCtx.tolC = tolC;
        end

        if useOverride
            %% ---- mask-constrained refit on the frozen support -----------
            S_k = find(maskOverride{phaseIter}(:, m));
            [betaRefitStdK, interceptRefitStdK, statsRefitFinal] = ...
                ols_support_init(X_phase, Y_phase, wPhase, S_k, c_m, tolC, ...
                muscleNames{m}, phaseName);
            % The "adaptive" fields are not produced in this mode; mirror the
            % refit values so no NaN propagates into the (then discarded)
            % adaptive snapshots.
            betaAdaStd = betaRefitStdK;
            interceptAdaStd = interceptRefitStdK;
            betaRefitStd = betaRefitStdK;
            interceptRefitStd = interceptRefitStdK;
            Support.(phaseName){m} = S_k(:);
            stats_ada.(phaseName){m} = struct( ...
                'exitType', 'skipped_mask_override', ...
                'lambda2', 0, 'converged', true, 'iters', 0);
            pathInfo = struct();
            pathInfo.mode = 'mask_override';
            pathInfo.selectedIdx = 0;
            pathInfo.selectedAlpha = 1;
            pathInfo.selectedLambda2 = 0;
            pathInfo.selectedSupport = S_k(:);
            pathInfo.supportSize = numel(S_k);
            pathInfo.minTrainErrorRefit = NaN;
            pathInfo.thresholdTrainErrorRefit = NaN;
            pathInfo.selectedTrainErrorRefit = NaN;
            pathInfo.selectedTrainErrorAdaptive = NaN;
            pathInfo.tolSelect = tolSelThis;
            pathInfo.selectionMetric = lambdaPathConfig.selectionMetric;
        else
            %% ---- STEP 3: INITIAL WEIGHTED OLS ESTIMATE ------------------
            % Only uncensored samples (y > c+tol) are true observations; the
            % adaptive weights are built from this OLS estimate.
            Uidx = find(Y_phase > c_m + tolC);
            nU = numel(Uidx);

            if nU == 0
                warning('fit_adaptive_lasso_phase_model:NoUncensored', ...
                    'No uncensored samples for %s (%s). Using zero OLS.', ...
                    muscleNames{m}, phaseName);
                beta_OLS_std = zeros(p, 1);
                b_OLS_std = c_m;
            else
                X_U = X_phase(Uidx, :);
                y_U = Y_phase(Uidx);
                w_U = max(wPhase(Uidx), 0);
                augX = [X_U, ones(nU, 1)];
                rankDef = rank(augX) < min(size(augX));
                if rankDef
                    warning('fit_adaptive_lasso_phase_model:RankDeficient', ...
                        'OLS for %s (%s) is rank-deficient (nU=%d, p=%d). Using pinv.', ...
                        muscleNames{m}, phaseName, nU, p);
                end

                coeffs = solve_initial_estimate(augX, y_U, w_U, rankDef, opts);

                if opts.robustInitIter > 0 && nU >= 5 && sum(w_U) > 0
                    for it = 1:opts.robustInitIter
                        res = y_U - augX * coeffs;
                        fitH = w_U > 0;
                        if ~any(fitH)
                            break;
                        end
                        rH = res(fitH);
                        s = 1.4826 * median(abs(rH - median(rH)));
                        if ~isfinite(s) || s < 1e-8
                            s = 1e-8;
                        end
                        delta = opts.huberDeltaFactor * s;
                        wH = ones(nU, 1);
                        wH(fitH) = min(1, delta ./ max(abs(rH), eps));
                        coeffs = solve_initial_estimate(augX, y_U, w_U .* wH, rankDef, opts);
                    end
                end

                beta_OLS_std = coeffs(1:p);
                b_OLS_std = coeffs(end);
            end

            beta_OLS_orig = beta_OLS_std ./ sX.';
            b_OLS_orig = b_OLS_std - muX * beta_OLS_orig;
            beta_OLS.(phaseName)(:, m) = beta_OLS_orig;
            b_OLS.(phaseName)(m) = b_OLS_orig;

            %% ---- STEP 4: ADAPTIVE WEIGHTS ------------------------------
            % Zou (2006): large OLS coefficients get a small penalty.  The
            % epsilon_ols floor avoids division by zero.
            w = 1 ./ max(abs(beta_OLS_std), epsilon_ols).^gamma;
            if any(~isfinite(w))
                error('fit_adaptive_lasso_core:BadWeights', ...
                    'Non-finite adaptive weights for %s (%s).', ...
                    muscleNames{m}, phaseName);
            end
            if ~isempty(opts.adaptiveWeightClip)
                % Median-normalise, then clip: without this a near-zero
                % initial coefficient turns into a 1e3-1e5 penalty and the
                % feature can never enter the path.
                medW = median(w);
                if isfinite(medW) && medW > 0
                    w = min(max(w / medW, opts.adaptiveWeightClip(1)), ...
                        opts.adaptiveWeightClip(2));
                end
            end
            W.(phaseName)(:, m) = w;

            %% ---- STEP 5: ADAPTIVE LASSO VIA sgl_fit (LAMBDA PATH) ------
            % penaltyWeight combines the OLS-adaptive and engineering priors.
            % The path walks from strong to weak penalty with warm starts.
            penaltyWeight = w .* penaltyMatrix{phaseIter}(:, m);
            X_star = X_phase .* (1 ./ penaltyWeight)';
            [lambda2Max, b0AtZero, lambdaMaxInfo] = ...
                compute_lambda2_max_censored(X_star, Y_phase, c_m, rho, tolC, wPhase);
            b0AtZero = min(max(b0AtZero, opts.parameterBounds(1)), opts.parameterBounds(2));

            if lambda2Max > 0
                alphaGridThis = lambdaPathConfig.alphaGrid;
                lambdaGridThis = lambda2Max * alphaGridThis;
            else
                alphaGridThis = 1;
                lambdaGridThis = 0;
            end

            nPath = numel(lambdaGridThis);
            betaStarStdPath = zeros(p, nPath);
            betaAdaStdPath = zeros(p, nPath);
            interceptAdaStdPath = zeros(1, nPath);
            betaRefitStdPath = zeros(p, nPath);
            interceptRefitStdPath = zeros(1, nPath);
            trainErrorAdaptive = nan(nPath, 1);
            trainErrorRefit = nan(nPath, 1);
            supportSize = zeros(nPath, 1);
            supportPath = cell(nPath, 1);
            statsAdaPath = cell(nPath, 1);
            statsRefitPath = cell(nPath, 1);

            prevBetaStarStd = zeros(p, 1);
            prevInterceptStd = b0AtZero;
            if useFast
                scaleLasso = sX(:) .* penaltyWeight(:);
                prevBetaOrig = zeros(p, 1);
                prevB0Orig = b0AtZero;
                refitCacheKeys = {};
                refitCacheBStd = {};
                refitCacheIStd = {};
                refitCacheStats = {};
            end

            for kk = 1:nPath
                lambda2_k = lambdaGridThis(kk);
                if lambda2Max <= 0
                    betaStarStdK = zeros(p, 1);
                    interceptAdaStdK = b0AtZero;
                    statsAdaK = struct('exitType', 'degenerate_lambda2max_zero', ...
                        'lambda2', lambda2_k, ...
                        'converged', true, 'iters', 0);
                elseif useFast
                    lamVecOrig = lambda2_k .* scaleLasso;
                    [betaOrigAdaK, b0OrigAdaK, statsAdaK] = fista_lasso_fast( ...
                        fastCtx, lamVecOrig, prevBetaOrig, prevB0Orig, ...
                        opts.fastLassoTol, optsCommon.maxIter);
                    betaStarStdK = betaOrigAdaK .* scaleLasso;
                    interceptAdaStdK = b0OrigAdaK + muX * betaOrigAdaK;
                    prevBetaOrig = betaOrigAdaK;
                    prevB0Orig = b0OrigAdaK;
                else
                    optsM = optsCommon;
                    optsM.muscleName = [muscleNames{m}, '_', phaseName, ...
                        '_path_', num2str(kk)];
                    optsM.c = c_m;
                    optsM.rho = rho;
                    optsM.beta0 = prevBetaStarStd;
                    optsM.b0 = prevInterceptStd;
                    optsM.doWarmStart = true;
                    optsM.sampleWeight = wPhase;
                    optsM.originalScale = sX(:) .* penaltyWeight(:);
                    optsM.fixedBeta = false(p, 1);
                    [betaStarStdK, interceptAdaStdK, ~, statsAdaK] = ...
                        sgl_fit_original_bounds(X_star, Y_phase, lambda2_k, optsM);
                end

                betaAdaStdK = betaStarStdK ./ penaltyWeight;
                S_k = find(abs(betaAdaStdK) > nzTol);

                if isempty(S_k)
                    betaRefitStdK = zeros(p, 1);
                    interceptRefitStdK = b0AtZero;
                    statsRefitK = struct('exitType', 'intercept_only_empty_support', ...
                        'lambda2', 0, 'converged', true, 'iters', 0);
                elseif useFast
                    key = sprintf('%d,', S_k);
                    ci = find(strcmp(refitCacheKeys, key), 1);
                    if ~isempty(ci)
                        betaRefitStdK = refitCacheBStd{ci};
                        interceptRefitStdK = refitCacheIStd{ci};
                        statsRefitK = refitCacheStats{ci};
                    else
                        [betaRefitStdK, interceptRefitStdK, statsRefitK] = ...
                            refit_support_newton_fast(fastCtx, S_k, ...
                            betaOrigAdaK(S_k), b0OrigAdaK, opts.fastRefitTol);
                        refitCacheKeys{end + 1} = key; %#ok<AGROW>
                        refitCacheBStd{end + 1} = betaRefitStdK; %#ok<AGROW>
                        refitCacheIStd{end + 1} = interceptRefitStdK; %#ok<AGROW>
                        refitCacheStats{end + 1} = statsRefitK; %#ok<AGROW>
                    end
                else
                    X_refit = X_phase;
                    nonS = setdiff(1:p, S_k);
                    X_refit(:, nonS) = 0;
                    beta0Refit = betaAdaStdK;
                    beta0Refit(nonS) = 0;

                    optsRefit = optsCommon;
                    optsRefit.muscleName = [muscleNames{m}, '_', phaseName, ...
                        '_refit_path_', num2str(kk)];
                    optsRefit.c = c_m;
                    optsRefit.rho = rho;
                    optsRefit.doWarmStart = true;
                    optsRefit.beta0 = beta0Refit;
                    optsRefit.b0 = interceptAdaStdK;
                    optsRefit.sampleWeight = wPhase;
                    optsRefit.fixedBeta = false(p, 1);
                    optsRefit.fixedBeta(nonS) = true;
                    [betaRefitStdK, interceptRefitStdK, ~, statsRefitK] = ...
                        sgl_fit_original_bounds(X_refit, Y_phase, 0, optsRefit);
                    betaRefitStdK(nonS) = 0;
                end

                yPredAdaK = max(X_phase * betaAdaStdK + interceptAdaStdK, c_m);
                trainErrorAdaptive(kk) = weighted_rmse(Y_phase, yPredAdaK, wPhase);

                yPredRefitK = max(X_phase * betaRefitStdK + interceptRefitStdK, c_m);
                trainErrorRefit(kk) = weighted_rmse(Y_phase, yPredRefitK, wPhase);

                betaStarStdPath(:, kk) = betaStarStdK;
                betaAdaStdPath(:, kk) = betaAdaStdK;
                interceptAdaStdPath(kk) = interceptAdaStdK;
                betaRefitStdPath(:, kk) = betaRefitStdK;
                interceptRefitStdPath(kk) = interceptRefitStdK;
                supportPath{kk} = S_k;
                supportSize(kk) = numel(S_k);
                statsAdaPath{kk} = compact_stats(statsAdaK);
                statsRefitPath{kk} = compact_stats(statsRefitK);

                prevBetaStarStd = betaStarStdK;
                prevInterceptStd = interceptAdaStdK;
            end

            % Selection rule: 'tolSelect' = sparsest lambda within
            % (1+tolSelect) of the minimum refit RMSE; 'knee' = Kneedle knee of
            % this muscle-group's own (support, RMSE) path, restricted to
            % support >= minSupport.
            validErr = isfinite(trainErrorRefit);
            if ~any(validErr)
                error('fit_adaptive_lasso_core:NoValidPathRMSE', ...
                    'No finite refit errors for %s (%s).', muscleNames{m}, phaseName);
            end
            [minErr, localMinPos] = min(trainErrorRefit(validErr));
            validIdx = find(validErr);
            minIdx = validIdx(localMinPos);
            thresholdErr = NaN;
            switch selMode
                case 'tolselect'
                    thresholdErr = (1 + tolSelThis) * minErr;
                    feasibleIdx = find(validErr & ...
                        trainErrorRefit <= thresholdErr + 10 * eps(max(1, thresholdErr)));
                    if isempty(feasibleIdx)
                        selectedIdx = minIdx;
                    else
                        selectedIdx = feasibleIdx(1);
                    end
                case 'knee'
                    selectedIdx = knee_index_path(supportSize, trainErrorRefit, ...
                        validErr, minSup);
            end

            interceptAdaStd = interceptAdaStdPath(selectedIdx);
            betaAdaStd = betaAdaStdPath(:, selectedIdx);
            betaRefitStd = betaRefitStdPath(:, selectedIdx);
            interceptRefitStd = interceptRefitStdPath(selectedIdx);
            S_k = supportPath{selectedIdx};
            Support.(phaseName){m} = supportPath{selectedIdx};
            stats_ada.(phaseName){m} = statsAdaPath{selectedIdx};
            statsRefitFinal = statsRefitPath{selectedIdx};

            pathInfo = struct();
            pathInfo.mode = 'full';
            pathInfo.alphaGrid = alphaGridThis;
            pathInfo.lambdaGrid = lambdaGridThis;
            pathInfo.lambda2Max = lambda2Max;
            pathInfo.b0AtZero = b0AtZero;
            pathInfo.lambdaMaxInfo = lambdaMaxInfo;
            pathInfo.trainErrorAdaptive = trainErrorAdaptive;
            pathInfo.trainErrorRefit = trainErrorRefit;
            pathInfo.supportSize = supportSize;
            pathInfo.supportPath = supportPath;
            pathInfo.selectedIdx = selectedIdx;
            pathInfo.selectedAlpha = alphaGridThis(selectedIdx);
            pathInfo.selectedLambda2 = lambdaGridThis(selectedIdx);
            pathInfo.selectedSupport = supportPath{selectedIdx};
            pathInfo.selectionMetric = lambdaPathConfig.selectionMetric;
            pathInfo.selectionMode = selMode;
            pathInfo.minSupport = minSup;
            pathInfo.tolSelect = tolSelThis;
            pathInfo.minTrainErrorRefit = minErr;
            pathInfo.thresholdTrainErrorRefit = thresholdErr;
            pathInfo.selectedTrainErrorRefit = trainErrorRefit(selectedIdx);
            pathInfo.selectedTrainErrorAdaptive = trainErrorAdaptive(selectedIdx);
            if opts.storeLambdaPath
                pathInfo.betaStarStdPath = betaStarStdPath;
                pathInfo.betaAdaStdPath = betaAdaStdPath;
                pathInfo.interceptAdaStdPath = interceptAdaStdPath;
                pathInfo.betaRefitStdPath = betaRefitStdPath;
                pathInfo.interceptRefitStdPath = interceptRefitStdPath;
            end
            pathInfo.statsAdaPath = statsAdaPath;
            pathInfo.statsRefitPath = statsRefitPath;
            pathInfo.robustIter = opts.robustIter;
        end

        %% ---- STEP 6: ROBUST HUBER IRLS ON THE SELECTED SUPPORT ---------
        % The path coefficients are only a warm start; the final values come
        % from Huber IRLS on the fixed support.  In mask_override mode the
        % support is the frozen consensus mask and the same loop is used.
        if useFast
            [betaRefitStdK, interceptRefitStdK, statsRefitFinal, wCur] = ...
                robust_support_refit_fast(fastCtx, X_phase, Y_phase, wPhase, ...
                S_k, c_m, rho, tolC, opts, betaRefitStd, interceptRefitStd);
        else
            [betaRefitStdK, interceptRefitStdK, statsRefitFinal, wCur] = ...
                robust_support_refit(X_phase, Y_phase, wPhase, S_k, c_m, rho, ...
                optsCommon, opts, betaRefitStd, interceptRefitStd, ...
                statsRefitFinal, muscleNames{m}, phaseName);
        end
        stats_refit.(phaseName){m} = compact_stats(statsRefitFinal);
        pathInfo.sampleWeight = wPhase;
        pathInfo.robustFinalWeights = wCur;
        LambdaPath.(phaseName){m} = pathInfo;

        if opts.verbose
            selLambda2 = 0;
            if isfield(pathInfo, 'selectedLambda2')
                selLambda2 = pathInfo.selectedLambda2;
            end
            fprintf(['[%s|%s] selectedIdx=%d | selectedLambda2=%.6g | ' ...
                'RMSE=%.6g | nnz=%d\n'], ...
                muscleNames{m}, phaseName, pathInfo.selectedIdx, selLambda2, ...
                weighted_rmse(Y_phase, max(X_phase * betaRefitStdK + ...
                interceptRefitStdK, c_m), wPhase), numel(S_k));
        end

        betaAdaOrig = betaAdaStd ./ sX.';
        interceptAdaOrig = interceptAdaStd - muX * betaAdaOrig;
        betaRefitOrig = betaRefitStdK ./ sX.';
        interceptRefitOrig = interceptRefitStdK - muX * betaRefitOrig;

        Beta_adaptive.(phaseName)(:, m) = betaAdaOrig;
        Intercept_adaptive.(phaseName)(m) = interceptAdaOrig;
        Beta_refit.(phaseName)(:, m) = betaRefitOrig;
        Intercept_refit.(phaseName)(m) = interceptRefitOrig;

        yPredAda = max(X_phase_orig * betaAdaOrig + interceptAdaOrig, c_m);
        YPred_adaptive.(phaseName){m} = yPredAda;
        RMSE_adaptive.(phaseName)(m) = weighted_rmse(Y_phase, yPredAda, wPhase);

        yPredRefit = max(X_phase_orig * betaRefitOrig + interceptRefitOrig, c_m);
        YPred_refit.(phaseName){m} = yPredRefit;
        RMSE_refit.(phaseName)(m) = weighted_rmse(Y_phase, yPredRefit, wPhase);

        YPred_adaptive_full(idx, m) = yPredAda;
        YPred_refit_full(idx, m) = yPredRefit;
    end
end

%% ===== ROUTE PREDICTIONS PER ROW (MUSCLE x STATE) =======================
% Every design row is predicted by the group its muscle uses in that row's
% target-frame state, so rows of a group the muscle does not use -- and rows
% of overlapping groups -- are covered by the assigned group.
if isfield(D, 'stateTarget') && ~isempty(D.stateTarget)
    stateT = double(D.stateTarget(:));
    for m = 1:numTargets
        for i = 1:nSamples
            g = route_group(muscleGroupAssign(m, :), opts.groupPhases, stateT(i), m);
            lab = phaseNames{g};
            YPred_refit_full(i, m) = max(X_orig(i, :) * Beta_refit.(lab)(:, m) + ...
                Intercept_refit.(lab)(m), c);
            if ~useOverride
                YPred_adaptive_full(i, m) = max(X_orig(i, :) * Beta_adaptive.(lab)(:, m) + ...
                    Intercept_adaptive.(lab)(m), c);
            end
        end
    end
end

if ~useOverride && ...
        (any(isnan(YPred_adaptive_full(:))) || any(isnan(YPred_refit_full(:))))
    warning('fit_adaptive_lasso_phase_model:PredictionGap', ...
        'Stitched predictions contain NaN values. Check phase mapping.');
end

if useOverride
    RMSE_adaptive_full = nan(1, numTargets);
else
    RMSE_adaptive_full = sqrt(sum(wAll .* (Y - YPred_adaptive_full).^2, 1) ./ ...
        max(sum(wAll), eps)).';
end
RMSE_refit_full = sqrt(sum(wAll .* (Y - YPred_refit_full).^2, 1) ./ ...
    max(sum(wAll), eps)).';

%% ===== SUMMARY ==========================================================
if opts.verbose && ~useOverride
    fprintf('\n===== MULTI-MUSCLE ADAPTIVE LASSO SUMMARY (PHASE-SPECIFIC) =====\n');
    for m = 1:numTargets
        for phaseIter = 1:numel(phaseNames)
            phaseName = phaseNames{phaseIter};
            pathInfo = LambdaPath.(phaseName){m};
            fprintf(['[%s|%s] OLS_nnz=%d | Ada_nnz=%d | Refit_nnz=%d | ' ...
                'RMSE_ada=%.4g | RMSE_refit=%.4g | lambda2Sel=%.4g\n'], ...
                muscleNames{m}, phaseName, ...
                nnz(abs(beta_OLS.(phaseName)(:, m)) > nzTol), ...
                nnz(abs(Beta_adaptive.(phaseName)(:, m)) > nzTol), ...
                nnz(abs(Beta_refit.(phaseName)(:, m)) > nzTol), ...
                RMSE_adaptive.(phaseName)(m), RMSE_refit.(phaseName)(m), ...
                pathInfo.selectedLambda2);
        end
    end
elseif opts.verbose
    fprintf('\n===== MASK-CONSTRAINED REFIT SUMMARY =====\n');
    for m = 1:numTargets
        parts = cell(1, numel(phaseNames));
        for g = 1:numel(phaseNames)
            lab = phaseNames{g};
            parts{g} = sprintf('%s=%d (RMSE %.4g)', lab, ...
                numel(Support.(lab){m}), RMSE_refit.(lab)(m));
        end
        fprintf('[%s] frozen nnz: %s\n', muscleNames{m}, strjoin(parts, ' | '));
    end
end

%% ===== ASSEMBLE OUTPUTS =================================================
stoFile = '';
if isfield(D, 'stoFile')
    stoFile = D.stoFile;
end
if isfield(D, 'featureNames')
    featureNames = D.featureNames;
else
    featureNames = {};
end

fit = struct();
fit.source       = opts.source;
fit.stoFile      = stoFile;
fit.mode         = ternary_str(useOverride, 'mask_override', 'full');
fit.solverBackend = opts.solverBackend;
fit.refitOnly    = useOverride;
fit.muscleNames  = muscleNames;
fit.X            = X_orig;
fit.X_std        = X_std;
fit.featureScaling = struct('muX', muX, 'sX', sX);
fit.parameterBounds = opts.parameterBounds;
fit.penaltyMatrix = penaltyMatrix;
fit.Y            = Y;
fit.phase        = struct('stanceIdx', stanceIdx, 'swingIdx', swingIdx, ...
    'stanceMask', stanceMask, 'swingMask', swingMask);
for g = 1:numel(phaseNames)
    fit.phase.([phaseNames{g} 'Idx'])  = grpIdx{g};
    fit.phase.([phaseNames{g} 'Mask']) = grpMask{g};
end
fit.muscleGroupAssign   = muscleGroupAssign;
fit.muscleGroupFallback = muscleGroupFallback;
fit.sampleWeight = wAll;
fit.robustInitIter = opts.robustInitIter;
fit.robustIter   = opts.robustIter;
fit.beta_OLS     = beta_OLS;
fit.b_OLS        = b_OLS;
fit.W            = W;
fit.Beta_adaptive = Beta_adaptive;
fit.Intercept_adaptive = Intercept_adaptive;
fit.YPred_adaptive = YPred_adaptive_full;
fit.YPred_adaptive_phase = YPred_adaptive;
fit.RMSE_adaptive = RMSE_adaptive;
fit.RMSE_adaptive_full = RMSE_adaptive_full;
fit.stats_ada    = stats_ada;
fit.S            = Support;
fit.Beta_refit   = Beta_refit;
fit.Intercept_refit = Intercept_refit;
fit.YPred_refit  = YPred_refit_full;
fit.YPred_refit_phase = YPred_refit;
fit.RMSE_refit   = RMSE_refit;
fit.RMSE_refit_full = RMSE_refit_full;
fit.stats_refit  = stats_refit;
fit.lambdaPathConfig = lambdaPathConfig;
fit.options      = opts;
fit.LambdaPath   = LambdaPath;
fit.featureNames = featureNames;

% In mask_override mode the adaptive snapshots were never produced; remove
% them instead of leaving misleading numbers behind.
if useOverride
    fit.beta_OLS = [];
    fit.b_OLS = [];
    fit.W = [];
    fit.Beta_adaptive = [];
    fit.Intercept_adaptive = [];
    fit.YPred_adaptive = [];
    fit.YPred_adaptive_phase = [];
    fit.RMSE_adaptive = [];
    fit.RMSE_adaptive_full = [];
    fit.stats_ada = [];
    fit.LambdaPath = [];
end

% ---- grouped controller struct ----
% beta entries at/below nzTol are forced to exact structural zeros because
% load_lasso_reflex_controller.m rejects any non-zero where mask is false.
% In mask_override mode the mask comes from the consensus and the coefficients
% are left untouched (a small in-mask coefficient is still a real parameter).
%% ---- grouped controller struct (generic over groups) ----
% beta entries at/below nzTol are forced to exact structural zeros because
% load_lasso_reflex_controller.m rejects any non-zero where mask is false.
% A (muscle, group) pair the muscle does not use carries neither gains nor a
% bias, so it never enters the optimisable parameter vector.

lasso = struct();
lasso.format    = 'grouped';
lasso.nPhases   = 5;
lasso.phaseIds  = 0:4;
lasso.nGroups   = numel(phaseNames);
lasso.groups    = struct();
nGainTotal = 0;
for g = 1:numel(phaseNames)
    lab = phaseNames{g};
    betaG = fit.Beta_refit.(lab);
    if useOverride
        maskG = logical(maskOverride{g});
    else
        betaG(abs(betaG) <= nzTol) = 0;
        maskG = abs(betaG) > nzTol;
    end
    unused = ~muscleGroupAssign(:, g);
    maskG(:, unused) = false;
    betaG(:, unused) = 0;
    lasso.groups(g).label  = lab;
    lasso.groups(g).phases = opts.groupPhases{g};
    lasso.groups(g).beta   = betaG;
    lasso.groups(g).bias   = fit.Intercept_refit.(lab)(:)';
    lasso.groups(g).mask   = maskG;
    nGainTotal = nGainTotal + nnz(maskG);
end
lasso.muscleGroupAssign   = muscleGroupAssign;
lasso.muscleGroupFallback = muscleGroupFallback;

lasso.featureNames = featureNames;
lasso.muscleNames  = muscleNames;
lasso.source       = opts.source;
lasso.datasetFile  = stoFile;
lasso.created      = char(datetime);
lasso.preprocessing = opts.preprocessing;
lasso.parameterBounds = opts.parameterBounds;
lasso.penaltyMatrix = penaltyMatrix;

if opts.verbose
    nBiasTotal = nnz(muscleGroupAssign);
    fprintf('\n===== LASSO controller assembled (grouped format) =====\n');
    for g = 1:numel(phaseNames)
        fprintf('  %-8s nnz(beta) = %d, biases = %d\n', phaseNames{g}, ...
            nnz(lasso.groups(g).mask), nnz(muscleGroupAssign(:, g)));
    end
    fprintf('  total optimizable parameters = %d\n', nGainTotal + nBiasTotal);
    fprintf('=======================================================\n');
end
end

%% ========================================================================
% Local: 'fast' solver helpers (L1 penalty only; original feature units).
% ========================================================================
function [betaRefitStdK, interceptRefitStdK, statsK] = refit_support_newton_fast( ...
    ctx, S_k, beta0OrigS, b0Orig, tolPg)
p = numel(ctx.lower);
cols = [S_k(:); p + 1];
lo = [ctx.lower(S_k); ctx.bLo];
hi = [ctx.upper(S_k); ctx.bHi];
[zS, iters, converged, fVal, exitType] = newton_box_hinge_fast( ...
    ctx.GU(cols, cols), ctx.hU(cols), ctx.constU, ctx.XCa(:, cols), ctx.wC, ...
    ctx.c, ctx.rho, lo, hi, [beta0OrigS(:); b0Orig], tolPg, 200);
betaOrigFull = zeros(p, 1);
betaOrigFull(S_k) = zS(1:end-1);
bOrig = zS(end);
betaRefitStdK = betaOrigFull .* ctx.sXcol;
interceptRefitStdK = bOrig + ctx.muXrow * betaOrigFull;
statsK = struct('exitType', exitType, 'iters', iters, 'converged', converged, ...
    'nnz', nnz(betaRefitStdK), 'lambda2', 0, 'c', ctx.c, ...
    'rho', ctx.rho, 'Ucount', numel(ctx.Uidx), 'Ccount', numel(ctx.Cidx), ...
    'objHist', fVal);
end

function [betaS, bS, statsFinal, wCur] = robust_support_refit_fast( ...
    ctx, X_phase, Y_phase, wPhase, S_k, c_m, rho, tolC, opts, beta0, b0)
p = size(X_phase, 2);
nonS = setdiff(1:p, S_k);
cols = [S_k(:); p + 1];
XU_sub = ctx.XU_a(:, cols);
XCa_sub = ctx.XCa(:, cols);
loSub = [ctx.lower(S_k); ctx.bLo];
hiSub = [ctx.upper(S_k); ctx.bHi];

betaOrig0 = beta0(:) ./ ctx.sXcol;
bOrig0 = b0 - ctx.muXrow * betaOrig0;
zCur = [betaOrig0(S_k); bOrig0];
wCur = wPhase;
betaS = beta0(:);
bS = b0;
iters = 0;
converged = true;
exitType = 'skipped';
fVal = 0;

for it = 1:max(1, opts.robustIter)
    wCurPos = max(wCur, 0);
    wUC = wCurPos(ctx.Uidx);
    wCC = wCurPos(ctx.Cidx);
    GU_s = (XU_sub' .* wUC') * XU_sub;
    hU_s = XU_sub' * (wUC .* ctx.yU);
    constU_s = 0.5 * sum(wUC .* (ctx.yU.^2));
    [zCur, iters, converged, fVal, exitType] = newton_box_hinge_fast( ...
        GU_s, hU_s, constU_s, XCa_sub, wCC, c_m, rho, loSub, hiSub, zCur, ...
        opts.fastRefitTol, 200);
    betaOrigFull = zeros(p, 1);
    betaOrigFull(S_k) = zCur(1:end-1);
    bOrigCur = zCur(end);
    betaS = betaOrigFull .* ctx.sXcol;
    betaS(nonS) = 0;
    bS = bOrigCur + ctx.muXrow * betaOrigFull;

    latent = X_phase * betaS + bS;
    isCensored = Y_phase <= c_m + tolC;
    fitU = ~isCensored & wPhase > 0;
    if any(fitU)
        resU = Y_phase(fitU) - latent(fitU);
        s = 1.4826 * median(abs(resU - median(resU)));
        if ~isfinite(s) || s < 1e-8
            s = 1e-8;
        end
        delta = opts.huberDeltaFactor * s;
        wH = ones(size(Y_phase));
        wH(fitU) = min(1, delta ./ max(abs(resU), eps));
        wCur = wPhase .* wH;
    else
        wCur = wPhase;
    end
end

statsFinal = struct('exitType', exitType, 'iters', iters, ...
    'converged', converged, 'nnz', nnz(betaS), 'lambda2', 0, ...
    'c', c_m, 'rho', rho, 'Ucount', numel(ctx.Uidx), ...
    'Ccount', numel(ctx.Cidx), 'objHist', fVal);
end

function [betaOrig, b0, stats] = fista_lasso_fast(ctx, lamVec, beta0, b00, tol, maxIter)
GU = ctx.GU;
hU = ctx.hU;
constU = ctx.constU;
XCa = ctx.XCa;
wC = ctx.wC;
c = ctx.c;
rho = ctx.rho;
lo = [ctx.lower; ctx.bLo];
hi = [ctx.upper; ctx.bHi];

z = min(max([beta0; b00], lo), hi);
yZ = z;
tF = 1;
L = 1e-6;   % initial Lipschitz guess, refined by backtracking each solve
prevObj = Inf;
iters = 0;
exitType = 'maxIter';

for k = 1:maxIter
    zOld = z;
    tCy = XCa * yZ - c;
    pCy = max(tCy, 0);
    gy = GU * yZ - hU + rho * (XCa' * (wC .* pCy));
    fy = 0.5 * (yZ' * (GU * yZ)) - hU' * yZ + constU + 0.5 * rho * sum(wC .* (pCy.^2));
    Ltry = 0.8 * L;
    accepted = false;
    for bt = 1:60
        v = yZ - gy / Ltry;
        vB = sign(v(1:end-1)) .* max(abs(v(1:end-1)) - lamVec / Ltry, 0);
        zCand = min(max([vB; v(end)], lo), hi);
        d = zCand - yZ;
        tCc = XCa * zCand - c;
        pCc = max(tCc, 0);
        fc = 0.5 * (zCand' * (GU * zCand)) - hU' * zCand + constU + ...
            0.5 * rho * sum(wC .* (pCc.^2));
        if fc <= fy + gy' * d + 0.5 * Ltry * sum(d .* d) + 1e-14 * max(1, abs(fy))
            accepted = true;
            break;
        end
        Ltry = 1.5 * Ltry;
    end
    if ~accepted
        exitType = 'lineSearchFailed';
        break;
    end
    L = Ltry;
    z = zCand;
    obj = fc + sum(lamVec .* abs(z(1:end-1)));
    iters = k;
    if k > 10
        if obj > prevObj + 1e-13 * max(1, abs(prevObj))
            tF = 1;
            yZ = zOld;
            prevObj = obj;
            continue;
        end
        if norm(z - zOld) / max(1, norm(zOld)) <= tol
            exitType = 'tol_relChange';
            break;
        end
    end
    prevObj = obj;
    tFNew = (1 + sqrt(1 + 4 * tF^2)) / 2;
    mom = (tF - 1) / tFNew;
    yZ = z + mom * (z - zOld);
    tF = tFNew;
end

converged = strcmp(exitType, 'tol_relChange');
pF = max(XCa * z - c, 0);
lastObj = 0.5 * (z' * (GU * z)) - hU' * z + constU + ...
    0.5 * rho * sum(wC .* (pF.^2)) + sum(lamVec .* abs(z(1:end-1)));
stats = struct('exitType', exitType, 'iters', iters, 'converged', converged, ...
    'nnz', nnz(z(1:end-1)), 'lambda2', lamVec, 'c', c, 'rho', rho, ...
    'Ucount', numel(ctx.Uidx), 'Ccount', numel(ctx.Cidx), 'objHist', lastObj);
betaOrig = z(1:end-1);
b0 = z(end);
end

function [z, iters, converged, fVal, exitType] = newton_box_hinge_fast( ...
    GU, hU, constU, XCa, wC, c, rho, lo, hi, z0, tolPg, maxIter)
% Box-constrained convex piecewise quadratic via projected Newton + active set.
z = min(max(z0(:), lo), hi);
iters = 0;
converged = false;
exitType = 'maxIter';

for it = 1:maxIter
    tC = XCa * z - c;
    pC = max(tC, 0);
    g = GU * z - hU + rho * (XCa' * (wC .* pC));
    pg = z - min(max(z - g, lo), hi);
    if norm(pg, inf) <= tolPg
        converged = true;
        exitType = 'tol_projectedGrad';
        break;
    end

    atLo = (z - lo <= 1e-12) & (g > 0);
    atHi = (hi - z <= 1e-12) & (g < 0);
    free = ~(atLo | atHi | (hi - lo <= 1e-15));
    if ~any(free)
        d = -pg;
    else
        actH = tC > 0;
        Xa = XCa(actH, :);
        wHa = wC(actH);
        H = GU;
        if ~isempty(Xa)
            H = H + rho * (Xa' * (wHa .* Xa));
        end
        Hff = H(free, free) + 1e-12 * eye(nnz(free));
        d = zeros(size(z));
        d(free) = -(Hff \ g(free));
        if any(~isfinite(d))
            d = -pg;
        end
    end

    f0 = 0.5 * (z' * (GU * z)) - hU' * z + constU + 0.5 * rho * sum(wC .* (pC.^2));
    if ~(g' * d < 0)
        d = -pg;
    end

    alpha = 1;
    accepted = false;
    zTry = z;
    fTry = f0;
    for ls = 1:50
        zTry = min(max(z + alpha * d, lo), hi);
        pTry = max(XCa * zTry - c, 0);
        fTry = 0.5 * (zTry' * (GU * zTry)) - hU' * zTry + constU + ...
            0.5 * rho * sum(wC .* (pTry.^2));
        if fTry <= f0 + 1e-4 * (g' * (zTry - z)) + 1e-15 * max(1, abs(f0))
            accepted = true;
            break;
        end
        alpha = 0.5 * alpha;
    end
    if ~accepted
        exitType = 'lineSearchDone';
        break;
    end
    z = zTry;
    iters = it;
end

pF = max(XCa * z - c, 0);
fVal = 0.5 * (z' * (GU * z)) - hU' * z + constU + 0.5 * rho * sum(wC .* (pF.^2));
end

%% ========================================================================
% Local: robust Huber IRLS on a fixed support.
% ========================================================================
% Shared by the normal pipeline (warm start = the selected lambda solution)
% and by the mask-constrained refit (warm start = a support-restricted OLS).
% Only uncensored samples get residual-scale Huber weights; censored samples
% keep their base weight so rho still enforces the hinge constraint.
function k = knee_index_path(sz, er, valid, minSup)
%KNEE_INDEX_PATH  Kneedle knee of one (support size, refit RMSE) path.
%   The knee is the point of maximum distance below the chord joining the two
%   endpoints, computed on the Pareto-filtered (non-dominated) points only.
%   support = 0 (all-zero beta) is never admissible; minSup = 1 excludes it.
ok = valid(:) & isfinite(sz(:)) & isfinite(er(:)) & sz(:) >= minSup;
if ~any(ok)
    error('fit_adaptive_lasso_core:NoKneeCandidates', ...
        'No path point has finite RMSE and support >= %d.', minSup);
end
x = sz(ok); y = er(ok); idx = find(ok);
n = numel(x);
if n < 3
    k = idx(1);   % degenerate path: keep the sparsest admissible point
    return;
end
nd = true(n, 1);
for i = 1:n
    for j = 1:n
        if j ~= i && x(j) <= x(i) && y(j) <= y(i) && (x(j) < x(i) || y(j) < y(i))
            nd(i) = false;
            break;
        end
    end
end
x = x(nd); y = y(nd); idx = idx(nd);
[xs, is] = sort(x); y = y(is); idx = idx(is);
xn = (xs - min(xs)) / max(max(xs) - min(xs), eps);
yn = (y - min(y)) / max(max(y) - min(y), eps);
d = (1 - xn) - yn;
[~, j] = max(d);
k = idx(j);
end

function [beta, intercept, betaStd, stats] = sgl_fit_original_bounds( ...
    X, y, lambda2, opts)
% Solve the same standardized/adaptive problem in original feature units so
% that the box applies to the coefficients and intercept used by the controller.
bounds = opts.parameterBounds;
scale = opts.originalScale(:);
mu = opts.originalCenter(:);
p = size(X, 2);
if numel(scale) ~= p || numel(mu) ~= p || any(~isfinite(scale)) || any(scale <= 0)
    error('fit_adaptive_lasso_core:BadOriginalScale', ...
        'Original feature center/scale must contain one finite, positive scale per column.');
end

XOrig = X .* scale.' + mu.';
if ~isempty(opts.beta0)
    beta0Orig = opts.beta0(:) ./ scale;
    opts.b0 = opts.b0 - mu.' * beta0Orig;
    opts.beta0 = beta0Orig;
end

if isfield(opts, 'betaLowerVec') && ~isempty(opts.betaLowerVec)
    betaLower = opts.betaLowerVec(:);
    betaUpper = opts.betaUpperVec(:);
    if numel(betaLower) ~= p || numel(betaUpper) ~= p
        error('fit_adaptive_lasso_core:BadBetaBoundVec', ...
            'betaLowerVec / betaUpperVec must have %d entries.', p);
    end
else
    betaLower = repmat(bounds(1), p, 1);
    betaUpper = repmat(bounds(2), p, 1);
end
if ~isempty(opts.fixedBeta)
    fixed = logical(opts.fixedBeta(:));
    if numel(fixed) ~= p
        error('fit_adaptive_lasso_core:BadFixedBeta', 'fixedBeta must have one entry per feature.');
    end
    betaLower(fixed) = 0;
    betaUpper(fixed) = 0;
end
opts.betaLower = betaLower;
opts.betaUpper = betaUpper;
opts.interceptLower = bounds(1);
opts.interceptUpper = bounds(2);

[betaOrig, bOrig, ~, stats] = sgl_fit(XOrig, y, lambda2 .* scale, opts);
tol = 1e-7 * max(1, max(abs(bounds)));
assert(all(betaOrig >= betaLower - tol & betaOrig <= betaUpper + tol) && ...
    bOrig >= bounds(1) - tol && bOrig <= bounds(2) + tol, ...
    'Bounded LASSO returned a parameter outside its box.');

beta = betaOrig .* scale;
intercept = bOrig + mu.' * betaOrig;
betaStd = beta;
stats.originalBeta = betaOrig;
stats.originalIntercept = bOrig;
stats.parameterBounds = bounds;
end

function [betaS, bS, statsFinal, wCur] = robust_support_refit( ...
    X_phase, Y_phase, wPhase, S_k, c_m, rho, optsCommon, opts, ...
    beta0, b0, stats0, muscleName, phaseName)
p = size(X_phase, 2);
nonS = setdiff(1:p, S_k);
X_refit = X_phase;
X_refit(:, nonS) = 0;
wCur = wPhase;
betaS = beta0(:);
bS = b0;
statsFinal = stats0;

for it = 1:max(1, opts.robustIter)
    optsRefit = optsCommon;
    optsRefit.muscleName = [muscleName, '_', phaseName, '_robust_', num2str(it)];
    optsRefit.c = c_m;
    optsRefit.rho = rho;
    optsRefit.doWarmStart = true;
    optsRefit.beta0 = betaS;
    optsRefit.b0 = bS;
    optsRefit.sampleWeight = max(wCur, 0);
    optsRefit.fixedBeta = false(p, 1);
    optsRefit.fixedBeta(nonS) = true;

    [betaS, bS, ~, statsFinal] = sgl_fit_original_bounds(X_refit, Y_phase, 0, optsRefit);
    betaS(nonS) = 0;

    latent = X_phase * betaS + bS;
    isCensored = Y_phase <= c_m + optsCommon.tolCensor;
    fitU = ~isCensored & wPhase > 0;

    if any(fitU)
        resU = Y_phase(fitU) - latent(fitU);
        s = 1.4826 * median(abs(resU - median(resU)));
        if ~isfinite(s) || s < 1e-8
            s = 1e-8;
        end
        delta = opts.huberDeltaFactor * s;

        wH = ones(size(Y_phase));
        wH(fitU) = min(1, delta ./ max(abs(resU), eps));
        wCur = wPhase .* wH;
    else
        wCur = wPhase;
    end
end
end

%% ========================================================================
% Local: support-restricted weighted OLS, used to initialise the frozen-mask
% refit (mirrors STEP 3 but keeps only the frozen columns).
% ========================================================================
function [betaS, bS, stats0] = ols_support_init( ...
    X_phase, Y_phase, wPhase, S_k, c_m, tolC, muscleName, phaseName)
p = size(X_phase, 2);
nonS = setdiff(1:p, S_k);
X_refit = X_phase;
X_refit(:, nonS) = 0;

Uidx = find(Y_phase > c_m + tolC);
nU = numel(Uidx);
if nU == 0
    betaS = zeros(p, 1);
    bS = c_m;
else
    augX = [X_refit(Uidx, :), ones(nU, 1)];
    rankDef = rank(augX) < min(size(augX));
    coeffs = solve_weighted_ls(augX, Y_phase(Uidx), ...
        max(wPhase(Uidx), 0), rankDef);
    betaS = coeffs(1:p);
    betaS(nonS) = 0;
    bS = coeffs(end);
end
stats0 = struct('exitType', 'ols_support_init', 'lambda2', 0, ...
    'converged', true, 'iters', 0, 'muscle', muscleName, 'phase', phaseName);
end

%% ========================================================================
% Local: weighted least squares via row scaling.
% ========================================================================
function coeffs = solve_weighted_ls(augX, y, w, usePinv)
w = max(w(:), 0);
sw = sqrt(w);
if sum(w) <= 0
    sw = ones(size(w));
end
if usePinv
    coeffs = pinv(augX .* sw) * (y .* sw);
else
    coeffs = (augX .* sw) \ (y .* sw);
end
end

%% ========================================================================
% Local: weighted RMSE used for lambda selection and reporting.
% ========================================================================
function r = weighted_rmse(y, yhat, w)
w = max(w(:), 0);
if sum(w) <= 0
    r = sqrt(mean((y(:) - yhat(:)).^2));
else
    r = sqrt(sum(w .* (y(:) - yhat(:)).^2) / sum(w));
end
end

%% ========================================================================
% Local: keep only the small, useful part of an sgl_fit stats struct.
% ========================================================================
function s = compact_stats(st)
s = struct();
fields = {'exitType', 'iters', 'converged', 'nnz', 'lambda2', ...
          'c', 'rho', 'Ucount', 'Ccount'};
for i = 1:numel(fields)
    if isfield(st, fields{i})
        s.(fields{i}) = st.(fields{i});
    end
end
if isfield(st, 'objHist') && ~isempty(st.objHist)
    s.finalObjective = st.objHist(end);
end
end

%% ========================================================================
% Local: tiny ternary for strings (avoids an if/else in a struct literal).
% ========================================================================
function out = ternary_str(cond, a, b)
if cond
    out = a;
else
    out = b;
end
end

%% ========================================================================
% Local: initial estimate for the adaptive weights (OLS/Huber or ridge).
% ========================================================================
function coeffs = solve_initial_estimate(augX, y, w, usePinv, opts)
if isfield(opts, 'ridgeInit') && opts.ridgeInit > 0
    coeffs = solve_weighted_ridge(augX, y, w, opts.ridgeInit, usePinv);
else
    coeffs = solve_weighted_ls(augX, y, w, usePinv);
end
end

%% ========================================================================
% Local: weighted ridge with an unpenalised intercept.  The penalty is scaled
% by sum(w) so that, for standardised and roughly orthogonal features, the
% shrinkage factor is 1/(1 + lambdaR) -- the same scale as the L1 path.
% ========================================================================
function coeffs = solve_weighted_ridge(augX, y, w, lambdaR, usePinv)
w = max(w(:), 0);
sw = sqrt(w);
if sum(w) <= 0
    sw = ones(size(w));
end
A = augX .* sw;
b = y .* sw;
G = A' * A;
rhs = A' * b;
nCol = size(augX, 2);
pen = diag([ones(nCol - 1, 1); 0]);
G = G + (lambdaR * max(sum(w), eps)) * pen;
if usePinv
    coeffs = pinv(G) * rhs;
else
    coeffs = G \ rhs;
end
end

%% ========================================================================
% Local: group a muscle reads in a given gait state.  Exactly one of the
% groups the muscle is assigned to must contain the state.
% ========================================================================
function g = route_group(assignRow, groupPhases, state, m)
cand = find(assignRow(:)' & cellfun(@(ph) any(ph == state), groupPhases));
if numel(cand) ~= 1
    error('fit_adaptive_lasso_core:BadRoute', ...
        'Muscle %d state %g maps to %d assigned groups.', m, state, numel(cand));
end
g = cand;
end
