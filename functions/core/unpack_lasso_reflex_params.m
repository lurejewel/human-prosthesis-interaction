function reflexParams = unpack_lasso_reflex_params( ...
    paramVec, reflexParamMap, reflexTemplate)
% Name: unpack_lasso_reflex_params
% Description: Reconstruct structured controller parameters (beta cells and
%   bias cells) from a flat CMA-ES parameter vector, using the layout
%   described by reflexParamMap and the sparse mask from reflexTemplate.
%
%   Supports both 'grouped' and 'legacy' reflexParamMap layouts.
%   In grouped mode, the flat vector contains one set of parameters per
%   controller group (no duplication); these are expanded to per-phase
%   beta/bias cells for runtime use.
%
% Input:
%   paramVec       – N×1 flat parameter vector (or 1×N, automatically reshaped)
%   reflexParamMap – struct from load_lasso_reflex_controller
%   reflexTemplate – struct from load_lasso_reflex_controller
% Output:
%   reflexParams   – struct with fields: controllerType, nFeatures,
%                    nMusclesPerSide, nPhases, phaseIds, beta, bias, mask

paramVec = paramVec(:);
assert(numel(paramVec) == reflexParamMap.totalLen, ...
    'Parameter vector length (%d) does not match expected total (%d).', ...
    numel(paramVec), reflexParamMap.totalLen);

nPhases = reflexParamMap.nPhases;

reflexParams = struct();
reflexParams.controllerType  = 'lasso_linear_phase';
reflexParams.nFeatures       = reflexParamMap.nFeatures;
reflexParams.nMusclesPerSide = reflexParamMap.nMusclesPerSide;
reflexParams.nPhases         = nPhases;
reflexParams.phaseIds        = reflexParamMap.phaseIds;
reflexParams.beta            = cell(nPhases, 1);
reflexParams.bias            = cell(nPhases, 1);
reflexParams.mask            = reflexTemplate.mask;

if isfield(reflexParamMap, 'nGroups') && ~isempty(reflexParamMap.groups)
    % ======== GROUPED format ========
    % Unpack one beta/bias per group, then expand to per-state cells with
    % per-muscle routing (a muscle may read a different group in a given
    % state than the other muscles do).
    nGroups = reflexParamMap.nGroups;
    groupBeta = cell(nGroups, 1);
    groupBias = cell(nGroups, 1);

    for g = 1:nGroups
        gm = reflexParamMap.groups(g);

        % ---- reconstruct group beta ----
        betaMat = zeros(20, 9);
        betaMat(gm.betaLinIdx) = paramVec(gm.betaStart : gm.betaEnd);
        groupBeta{g} = betaMat;

        % ---- reconstruct group bias (only the muscles that use this group) --
        biasVec = zeros(1, 9);
        if isfield(gm, 'biasMuscleIdx') && ~isempty(gm.biasMuscleIdx)
            biasVec(gm.biasMuscleIdx) = paramVec(gm.biasStart : gm.biasEnd)';
        else
            biasVec = paramVec(gm.biasStart : gm.biasEnd)';
        end
        groupBias{g} = biasVec;
    end

    if isfield(reflexTemplate, 'groupOfMuscleState') && ...
            ~isempty(reflexTemplate.groupOfMuscleState)
        route = reflexTemplate.groupOfMuscleState;
    else
        route = repmat(reflexTemplate.groupOfPhase, 9, 1);
    end

    % ---- expand groups to per-state cells ----
    for p = 1:nPhases
        betaP = zeros(20, 9);
        biasP = zeros(1, 9);
        for m = 1:9
            g = route(m, p);
            betaP(:, m) = groupBeta{g}(:, m);
            biasP(m) = groupBias{g}(m);
        end

        % ---- structural-zero enforcement ----
        maskMat = reflexTemplate.mask{p};
        betaP(~maskMat) = 0;
        reflexParams.beta{p} = betaP;
        reflexParams.bias{p} = biasP;
    end
else
    % ======== LEGACY per-phase format ========
    for p = 1:nPhases
        ph = reflexParamMap.phases(p);

        % ---- reconstruct beta ----
        betaMat = zeros(20, 9);
        betaMat(ph.betaLinIdx) = paramVec(ph.betaStart : ph.betaEnd);
        reflexParams.beta{p} = betaMat;

        % ---- reconstruct bias ----
        reflexParams.bias{p} = paramVec(ph.biasStart : ph.biasEnd)';  % 1×9

        % ---- structural-zero enforcement ----
        maskMat = reflexTemplate.mask{p};
        betaMat(~maskMat) = 0;
        reflexParams.beta{p} = betaMat;
    end
end

end
