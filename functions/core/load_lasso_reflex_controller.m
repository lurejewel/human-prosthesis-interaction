function [initPara, reflexParamMap, reflexTemplate, initStatePath] = ...
    load_lasso_reflex_controller(lassoMatFile)
% Name: load_lasso_reflex_controller
% Description: Load and validate a LASSO-informed sparse linear phase
%   controller from a .mat file.  Returns the flat CMA-ES initial parameter
%   vector, a parameter-layout map, and a controller template struct.
%
%   Supports two LASSO struct formats:
%     - 'grouped' (v2): controllers shared across phase groups; parameters
%        are NOT duplicated in the flat vector.  Fields: .groups(g).beta,
%        .groups(g).bias, .groups(g).mask, .groups(g).phases, .groups(g).label.
%     - 'legacy'  (v1): per-phase beta/bias/mask cell arrays.  A `b` field is
%       accepted as an alias for `bias`, and a missing `phaseIds` defaults to
%       0:(nPhases-1).  The normalised struct is what the rest of this
%       function consumes (the old helper normalised a local copy and its
%       changes were lost).
%
% Input:
%   lassoMatFile – path to .mat file containing a 'lasso' struct (or a single
%                  struct variable)
% Output:
%   initPara       – N×1 column vector of optimizable parameters
%   reflexParamMap – struct describing the flat-vector layout
%   reflexTemplate – struct with masks, phase IDs, and metadata
%   initStatePath  – path to the per-experiment initial-state .sto packed
%                    by the LASSO identification (lasso.initStatePath);
%                    '' for legacy files that predate this field

%% ---- load and resolve variable ----
vars = whos('-file', lassoMatFile);
if isempty(vars)
    error('LASSO file "%s" is empty.', lassoMatFile);
end

contents = load(lassoMatFile);

if isfield(contents, 'lasso')
    lasso = contents.lasso;
elseif isscalar(vars) && isstruct(contents.(vars(1).name))
    lasso = contents.(vars(1).name);
else
    error(['LASSO file must contain a variable named "lasso" or a single ' ...
           'struct variable. Found: %s'], strjoin({vars.name}, ', '));
end

%% ---- detect format ----
if isfield(lasso, 'groups') && ~isempty(lasso.groups)
    useGrouped = true;
    nGroups = numel(lasso.groups);
    nPhases = lasso.nPhases;
else
    useGrouped = false;
    [nPhases, lasso] = validate_and_normalise(lasso);
end

%% ---- grouped format: fail early with a clear message ----
if useGrouped
    requiredGroupFields = {'label', 'phases', 'beta', 'bias', 'mask'};
    for g = 1:nGroups
        grp = lasso.groups(g);
        if ~isstruct(grp)
            error('lasso.groups(%d) must be a struct.', g);
        end
        for f = 1:numel(requiredGroupFields)
            if ~isfield(grp, requiredGroupFields{f})
                error('Group %d is missing required field "%s".', ...
                    g, requiredGroupFields{f});
            end
        end
    end
end

%% ---- build reflexTemplate ----
reflexTemplate = struct();
reflexTemplate.controllerType  = 'lasso_linear_phase';
reflexTemplate.nFeatures       = 20;
reflexTemplate.nMusclesPerSide = 9;
reflexTemplate.nPhases         = nPhases;
reflexTemplate.phaseIds        = lasso.phaseIds(:).';
if isfield(lasso, 'parameterBounds')
    reflexTemplate.parameterBounds = lasso.parameterBounds;
end

if useGrouped
    % ---- per-muscle group usage (absent = every muscle uses every group) --
    nMus = 9;
    if isfield(lasso, 'muscleGroupAssign') && ~isempty(lasso.muscleGroupAssign)
        groupAssign = logical(lasso.muscleGroupAssign);
        if isfield(lasso, 'muscleGroupFallback') && ~isempty(lasso.muscleGroupFallback)
            groupFallback = double(lasso.muscleGroupFallback);
        else
            groupFallback = zeros(nMus, nGroups);
        end
    else
        groupAssign = true(nMus, nGroups);
        groupFallback = zeros(nMus, nGroups);
    end
    if ~isequal(size(groupAssign), [nMus, nGroups]) || ...
            ~isequal(size(groupFallback), [nMus, nGroups])
        error('LASSO: muscleGroupAssign / muscleGroupFallback must be %d x %d.', ...
            nMus, nGroups);
    end

    % groupOfPhase / reflexParamMap.phases are only unambiguous when the groups
    % do not overlap.  Per-muscle routing covers any layout, but those legacy
    % fields would silently point at the wrong group.
    stateSeen = zeros(1, max(lasso.phaseIds) + 1);
    for g = 1:nGroups
        for ph = lasso.groups(g).phases
            stateSeen(ph + 1) = stateSeen(ph + 1) + 1;
        end
    end
    if any(stateSeen > 1)
        error(['LASSO: groups overlap, so groupOfPhase / reflexParamMap.phases ', ...
               'are ambiguous; use reflexTemplate.groupOfMuscleState instead.']);
    end

    % ---- grouped format: expand group masks to per-phase masks ----
    reflexTemplate.mask = cell(nPhases, 1);
    reflexTemplate.groupOfPhase = zeros(1, nPhases);
    reflexTemplate.nGroups = nGroups;
    reflexTemplate.groupLabels = cell(1, nGroups);
    reflexTemplate.groupPhases = cell(1, nGroups);
    reflexTemplate.groupAssign = groupAssign;
    reflexTemplate.groupFallback = groupFallback;
    % groupOfMuscleState(m, p): group read by muscle m in state phaseIds(p)
    reflexTemplate.groupOfMuscleState = zeros(nMus, nPhases);

    for g = 1:nGroups
        grp = lasso.groups(g);
        reflexTemplate.groupLabels{g} = grp.label;
        reflexTemplate.groupPhases{g} = grp.phases;
        for idx = 1:numel(grp.phases)
            ph = grp.phases(idx);
            phaseIdx = find(lasso.phaseIds == ph, 1);
            if isempty(phaseIdx)
                error('Group %d phase %d not found in lasso.phaseIds.', g, ph);
            end
            reflexTemplate.groupOfPhase(phaseIdx) = g;
        end
    end
    % (muscle x state) routing: exactly one assigned group must contain the state
    for p = 1:nPhases
        st = lasso.phaseIds(p);
        for m = 1:nMus
            cand = find(groupAssign(m, :) & arrayfun( ...
                @(gg) any(lasso.groups(gg).phases == st), 1:nGroups));
            if numel(cand) ~= 1
                error('LASSO: muscle %d state %g maps to %d assigned groups.', ...
                    m, st, numel(cand));
            end
            reflexTemplate.groupOfMuscleState(m, p) = cand;
        end
    end
    for p = 1:nPhases
        maskP = false(20, nMus);
        for m = 1:nMus
            maskP(:, m) = lasso.groups(reflexTemplate.groupOfMuscleState(m, p)).mask(:, m);
        end
        reflexTemplate.mask{p} = maskP;
    end
else
    % ---- legacy format ----
    if isfield(lasso, 'mask')
        reflexTemplate.mask = lasso.mask(:);  % column cell
    else
        reflexTemplate.mask = cell(nPhases, 1);
        for p = 1:nPhases
            reflexTemplate.mask{p} = abs(lasso.beta{p}) > 0;
        end
    end
end

% optional metadata
if isfield(lasso, 'featureNames')
    reflexTemplate.featureNames = lasso.featureNames;
end
if isfield(lasso, 'muscleNames')
    reflexTemplate.muscleNames = lasso.muscleNames;
end

%% ---- build reflexParamMap ----
reflexParamMap = struct();
reflexParamMap.controllerType  = 'lasso_linear_phase';
reflexParamMap.nFeatures       = 20;
reflexParamMap.nMusclesPerSide = 9;
reflexParamMap.nPhases         = nPhases;
reflexParamMap.phaseIds        = lasso.phaseIds(:).';
if isfield(lasso, 'parameterBounds')
    reflexParamMap.parameterBounds = lasso.parameterBounds;
end
reflexParamMap.phases          = [];

initPara = [];

if useGrouped
    % ---- grouped: one set of parameters per group (no duplication) ----
    reflexParamMap.nGroups = nGroups;
    reflexParamMap.groups  = [];

    for g = 1:nGroups
        grp = lasso.groups(g);

        % ---- validate shapes with clear error messages ----
        betaMat = grp.beta;
        if ~isnumeric(betaMat) || ~isequal(size(betaMat), [20, 9])
            error('Group %d (%s): beta must be a 20×9 numeric matrix, got %s.', ...
                g, grp.label, mat2str(size(betaMat)));
        end
        biasVec = grp.bias;
        if ~isnumeric(biasVec) || numel(biasVec) ~= 9
            error('Group %d (%s): bias must be numeric with 9 elements, got %s.', ...
                g, grp.label, mat2str(size(biasVec)));
        end
        biasVec = biasVec(:)';     % 1×9
        maskMat = grp.mask;
        if ~islogical(maskMat) || ~isequal(size(maskMat), [20, 9])
            error('Group %d (%s): mask must be a 20×9 logical matrix, got %s (%s).', ...
                g, grp.label, mat2str(size(maskMat)), class(maskMat));
        end

        % ---- validate mask consistency ----
        nonzeroOutsideMask = abs(betaMat(~maskMat)) > 0;
        if any(nonzeroOutsideMask)
            error('Group %d (%s): beta has non-zero entries where mask is false.', ...
                g, grp.label);
        end
        if isfield(lasso, 'parameterBounds')
            bounds = lasso.parameterBounds;
            tol = 1e-7 * max(1, max(abs(bounds)));
            if any(betaMat(:) < bounds(1)-tol | betaMat(:) > bounds(2)+tol) || ...
                    any(biasVec < bounds(1)-tol | biasVec > bounds(2)+tol)
                error('Group %d (%s): parameters exceed declared bounds [%g, %g].', ...
                    g, grp.label, bounds(1), bounds(2));
            end
        end

        betaLinIdx = find(maskMat);
        nBeta = numel(betaLinIdx);
        biasMuscleIdx = find(groupAssign(:, g));
        nBiasG = numel(biasMuscleIdx);

        betaStart = numel(initPara) + 1;
        betaEnd   = betaStart + nBeta - 1;
        biasStart = betaEnd + 1;
        biasEnd   = biasStart + nBiasG - 1;

        biasSel = biasVec(biasMuscleIdx);
        initPara = [initPara; betaMat(betaLinIdx); biasSel(:)];  %#ok<AGROW>

        reflexParamMap.groups(g).label         = grp.label;
        reflexParamMap.groups(g).phases        = grp.phases;
        reflexParamMap.groups(g).betaLinIdx    = betaLinIdx;
        reflexParamMap.groups(g).nBeta         = nBeta;
        reflexParamMap.groups(g).betaStart     = betaStart;
        reflexParamMap.groups(g).betaEnd       = betaEnd;
        reflexParamMap.groups(g).biasMuscleIdx = biasMuscleIdx;
        reflexParamMap.groups(g).biasStart     = biasStart;
        reflexParamMap.groups(g).biasEnd       = biasEnd;
    end

    % ---- also build per-phase map (for backward compatibility) ----
    for p = 1:nPhases
        g = reflexTemplate.groupOfPhase(p);
        gm = reflexParamMap.groups(g);
        reflexParamMap.phases(p).phaseId    = lasso.phaseIds(p);
        reflexParamMap.phases(p).groupIdx   = g;
        reflexParamMap.phases(p).betaLinIdx = gm.betaLinIdx;
        reflexParamMap.phases(p).nBeta      = gm.nBeta;
        reflexParamMap.phases(p).betaStart  = gm.betaStart;
        reflexParamMap.phases(p).betaEnd    = gm.betaEnd;
        reflexParamMap.phases(p).biasStart  = gm.biasStart;
        reflexParamMap.phases(p).biasEnd    = gm.biasEnd;
    end
else
    % ---- legacy: per-phase layout ----
    for p = 1:nPhases
        betaMat  = lasso.beta{p};   % 20×9
        biasVec  = lasso.bias{p}(:)';  % 1×9
        maskMat  = reflexTemplate.mask{p};

        % ---- validate mask consistency ----
        nonzeroOutsideMask = abs(betaMat(~maskMat)) > 0;
        if any(nonzeroOutsideMask)
            error('Phase %d: beta has non-zero entries where mask is false.', p);
        end

        % ---- column-major linear indices of sparse beta entries ----
        betaLinIdx = find(maskMat);   % column-major into 20×9
        nBeta      = numel(betaLinIdx);

        betaStart = numel(initPara) + 1;
        betaEnd   = betaStart + nBeta - 1;
        biasStart = betaEnd + 1;
        biasEnd   = biasStart + 8;   % 9 bias values

        % ---- append to flat vector ----
        initPara = [initPara; betaMat(betaLinIdx); biasVec(:)];  %#ok<AGROW>

        % ---- store per-phase map ----
        reflexParamMap.phases(p).phaseId   = lasso.phaseIds(p);
        reflexParamMap.phases(p).betaLinIdx = betaLinIdx;
        reflexParamMap.phases(p).nBeta     = nBeta;
        reflexParamMap.phases(p).betaStart = betaStart;
        reflexParamMap.phases(p).betaEnd   = betaEnd;
        reflexParamMap.phases(p).biasStart = biasStart;
        reflexParamMap.phases(p).biasEnd   = biasEnd;
    end
end

reflexParamMap.totalLen = numel(initPara);
initPara = initPara(:);  % column vector

%% ---- per-experiment initial-state path (optional metadata) ----
if isfield(lasso, 'initStatePath') && ~isempty(lasso.initStatePath)
    initStatePath = lasso.initStatePath;
else
    initStatePath = '';
end

%% ---- print summary (once, not inside optimisation) ----
if useGrouped
    fprintf('[LASSO controller] %d groups → %d phases, %d total optimizable parameters.\n', ...
        nGroups, nPhases, reflexParamMap.totalLen);
    for g = 1:nGroups
        gm = reflexParamMap.groups(g);
        fprintf('  Group %d (%s): phases [%s], %d non-zero beta entries, %d bias entries\n', ...
            g, gm.label, strjoin(string(gm.phases), ', '), gm.nBeta, ...
            numel(gm.biasMuscleIdx));
    end
else
    fprintf('[LASSO controller] %d phases loaded, %d total optimizable parameters.\n', ...
        nPhases, reflexParamMap.totalLen);
    for p = 1:nPhases
        fprintf('  Phase %d: %d non-zero beta entries, 9 bias entries\n', ...
            lasso.phaseIds(p), reflexParamMap.phases(p).nBeta);
    end
end

end

% ========================================================================
function [nPhases, lasso] = validate_and_normalise(lasso)
% Normalise a legacy (v1) per-phase LASSO struct and validate it.
% Returns the normalised struct as a second output: MATLAB passes structs by
% value, so normalising a local copy without returning it left the caller
% with the raw struct (missing phaseIds, `b` alias, column-cell layouts, ...).
%
% Normalisation:
%   - beta, bias (and mask, when present) become column cell arrays;
%   - `b` is accepted as an alias for `bias` and is copied to lasso.bias;
%   - missing phaseIds defaults to 0:(nPhases-1);
%   - each per-phase bias is stored as a 1x9 row vector.
% Validation:
%   - beta must be 26x9 numeric and bias must have 9 elements per phase;
%   - mask, when present, must be 26x9 logical per phase.

%% ---- required fields ----
if ~isfield(lasso, 'beta')
    error('Legacy LASSO struct must contain a "beta" field.');
end
if ~isfield(lasso, 'bias') && ~isfield(lasso, 'b')
    error('Legacy LASSO struct must contain a "bias" (or "b") field.');
end
if ~iscell(lasso.beta)
    error(['Legacy LASSO struct: "beta" must be a cell array of per-phase ' ...
           '20×9 matrices.']);
end
if isfield(lasso, 'bias')
    if ~iscell(lasso.bias)
        error(['Legacy LASSO struct: "bias" must be a cell array of ' ...
               'per-phase 9-element vectors.']);
    end
else
    if ~iscell(lasso.b)
        error(['Legacy LASSO struct: "b" (alias for "bias") must be a cell ' ...
               'array of per-phase 9-element vectors.']);
    end
end
if isfield(lasso, 'mask') && ~iscell(lasso.mask)
    error(['Legacy LASSO struct: "mask" must be a cell array of per-phase ' ...
           '20×9 logical matrices.']);
end

%% ---- phase count ----
if isfield(lasso, 'nPhases')
    nPhases = lasso.nPhases;
else
    nPhases = numel(lasso.beta);
end

% ---- normalise to column cell arrays ----
lasso.beta = lasso.beta(:);
if isfield(lasso, 'bias')
    lasso.bias = lasso.bias(:);
else
    % legacy v1 alias: `b` == `bias`
    lasso.bias = lasso.b(:);
end

if isfield(lasso, 'mask')
    lasso.mask = lasso.mask(:);
end

%% ---- phaseIds ----
if isfield(lasso, 'phaseIds')
    lasso.phaseIds = lasso.phaseIds(:)';
else
    lasso.phaseIds = 0:(nPhases-1);
end

%% ---- validation ----
assert(numel(lasso.beta) == nPhases, ...
    'nPhases (%d) != numel(beta) (%d).', nPhases, numel(lasso.beta));
assert(numel(lasso.bias) == nPhases, ...
    'nPhases (%d) != numel(bias) (%d).', nPhases, numel(lasso.bias));

for p = 1:nPhases
    [br, bc] = size(lasso.beta{p});
    assert(br == 20 && bc == 9, ...
        'Phase %d: beta must be 20×9, got %d×%d.', p, br, bc);
    biasVec = lasso.bias{p}(:)';
    assert(numel(biasVec) == 9, ...
        'Phase %d: bias must have 9 elements, got %d.', p, numel(biasVec));
    lasso.bias{p} = biasVec;

    if isfield(lasso, 'mask')
        [mr, mc] = size(lasso.mask{p});
        assert(mr == 20 && mc == 9, ...
            'Phase %d: mask must be 20×9, got %d×%d.', p, mr, mc);
        assert(islogical(lasso.mask{p}), ...
            'Phase %d: mask must be logical.', p);
    end
end
end
