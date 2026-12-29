function out = diagnose_lasso_structure(trialDir, opts)
%DIAGNOSE_LASSO_STRUCTURE  Read-only structural diagnostics of an identified
%   LASSO reflex controller.
%
%   out = diagnose_lasso_structure('experiments/SQR_walking')
%   out = diagnose_lasso_structure(trialDir, opts)
%
%   Reads (never writes) the three artefacts of one identification run:
%     <trial>/lasso/moco_lasso_dataset.mat      (ds)
%     <trial>/lasso/lasso_controller.mat        (lasso)
%     <trial>/lasso/lasso_fit_diagnostics.mat   (fit)
%   and writes into <trial>/lasso/diagnostics/:
%     structure_diagnostics.txt      human-readable report
%     inverse_dynamics.csv           c_eff / 1/c_eff vs identified K_F, K_L
%     gain_scale.csv                 physical gain vs standardised coefficient
%     effective_penalty.csv          adaptive weight x prior, per feature
%     per_state_rmse.csv             identified-controller error per gait state
%     identifiability_features.csv   R^2 of each feature on phase harmonics
%     identifiability_targets.csv    R^2 of each target on phase harmonics
%     baseline_comparison.csv        identified model vs trivial baselines
%     inverse_dynamics_scatter.png   K_F vs 1/c_eff
%     effective_penalty.png          median log10 effective penalty by category
%
%   The script never modifies the dataset, the controller, the fit
%   diagnostics or the initial-state file, so it can be re-run after every
%   identification without side effects.
%
%   opts (all optional):
%     controllerFile / diagFile / datasetMat   explicit artefact paths
%     outDir                                   default <trial>/lasso/diagnostics
%     makeFigures                              default true
%
%   See also identify_lasso_controller, fit_adaptive_lasso_core.

if nargin < 2, opts = struct(); end
addpath(fileparts(mfilename('fullpath')));
p = trial_paths(trialDir, opts);

datasetMat    = pick(opts, 'datasetMat',    fullfile(p.lassoOut, 'moco_lasso_dataset.mat'));
controllerFile = pick(opts, 'controllerFile', fullfile(p.lassoOut, 'lasso_controller.mat'));
diagMat       = pick(opts, 'diagFile',      fullfile(p.lassoOut, 'lasso_fit_diagnostics.mat'));
outDir        = pick(opts, 'outDir',        fullfile(p.lassoOut, 'diagnostics'));
makeFigures   = true;
if isfield(opts, 'makeFigures'), makeFigures = opts.makeFigures; end

assert(isfile(datasetMat),     'diagnose:noDataset',    'Dataset not found: %s', datasetMat);
assert(isfile(controllerFile), 'diagnose:noController', 'Controller not found: %s', controllerFile);
assert(isfile(diagMat),        'diagnose:noFit',        'Fit diagnostics not found: %s', diagMat);
if ~isfolder(outDir), mkdir(outDir); end

S = load(datasetMat);     ds    = S.ds;
C = load(controllerFile); lasso = C.lasso;
F = load(diagMat);        fit   = F.fit;

rep = {};   % report lines
rep{end+1} = '=====================================================================';
rep{end+1} = ' LASSO structure diagnostics (read-only)';
rep{end+1} = sprintf(' trial      : %s', p.name);
rep{end+1} = sprintf(' dataset    : %s', datasetMat);
rep{end+1} = sprintf(' controller : %s', controllerFile);
rep{end+1} = sprintf(' fit        : %s', diagMat);
rep{end+1} = sprintf(' created    : %s', char(datetime));
rep{end+1} = '=====================================================================';

%% ===================== 1. consistency checks =============================
delay  = fit.options.delaySteps;
cFloor = fit.options.c;
nT     = numel(ds.time);
nRows  = nT - delay;
nMus   = numel(fit.muscleNames);
nFeat  = size(fit.X, 2);
assert(size(fit.X, 1) == nRows, 'diagnose:rowMismatch', ...
    'fit.X has %d rows, dataset has %d - delaySteps(%d) = %d.', ...
    size(fit.X, 1), nT, delay, nRows);
assert(size(fit.Y, 2) == nMus, 'diagnose:targetMismatch', ...
    'fit.Y has %d columns, fit.muscleNames has %d.', size(fit.Y, 2), nMus);

% ---- rebuild the design matrix from the dataset and compare with fit.X ----
featNames = fit.featureNames(:);
Xrec = zeros(nRows, nFeat);
typeOf = cell(nFeat, 1);          % 'length' | 'force' | 'pelvis'
srcOf  = cell(nFeat, 1);          % source muscle ('' for pelvis)
for f = 1:nFeat
    nm = featNames{f};
    if endsWith(nm, '.fiber_length_norm')
        mus = extractBefore(nm, '.fiber_length_norm');
        col = find(strcmp(ds.muscleNames, mus), 1);
        assert(~isempty(col), 'diagnose:unknownFeatureSource', 'Feature %s not in dataset.', nm);
        Xrec(:, f) = ds.lCEN(1:nRows, col);
        typeOf{f} = 'length'; srcOf{f} = mus;
    elseif endsWith(nm, '.mtu_force_norm')
        mus = extractBefore(nm, '.mtu_force_norm');
        col = find(strcmp(ds.muscleNames, mus), 1);
        assert(~isempty(col), 'diagnose:unknownFeatureSource', 'Feature %s not in dataset.', nm);
        Xrec(:, f) = ds.fATN(1:nRows, col);
        typeOf{f} = 'force'; srcOf{f} = mus;
    elseif strcmp(nm, 'pelvis_tilt')
        col = find(strcmp(ds.qNames, 'pelvis_tilt'), 1);
        assert(~isempty(col), 'diagnose:noPelvisTilt', 'pelvis_tilt not in ds.qNames.');
        Xrec(:, f) = ds.q(1:nRows, col);
        typeOf{f} = 'pelvis'; srcOf{f} = '';
    elseif strcmp(nm, 'pelvis_tilt_u')
        col = find(strcmp(ds.qNames, 'pelvis_tilt'), 1);
        assert(~isempty(col), 'diagnose:noPelvisTilt', 'pelvis_tilt not in ds.qNames.');
        Xrec(:, f) = ds.qdot(1:nRows, col);
        typeOf{f} = 'pelvis'; srcOf{f} = '';
    else
        error('diagnose:unknownFeature', 'Unrecognised feature name: %s', nm);
    end
end
maxDiffX = max(abs(Xrec - fit.X), [], 'all');

% ---- weights: fit.sampleWeight must be ds.sampleWeight on the TARGET frame -
wExpected = ds.sampleWeight((delay + 1):nT);
wExpected = double(wExpected(:));
maxDiffW = max(abs(fit.sampleWeight(:) - wExpected));

% ---- per-design-row state / contact (target frame) -----------------------
stateT = ds.phase.stateR((delay + 1):nT);
stateT = double(stateT(:));
contactR = logical(ds.phase.contactR((delay + 1):nT));
contactL = logical(ds.phase.contactL((delay + 1):nT));
doubleSupport = contactR & contactL;
w = fit.sampleWeight(:);
valid = w > 0;

% ---- activation on the FEATURE frame (features were built from it) -------
actCols = zeros(1, nMus);
for m = 1:nMus
    actCols(m) = find(strcmp(ds.muscleNames, fit.muscleNames{m}), 1);
    assert(~isempty(actCols(m)), 'diagnose:unknownMuscle', ...
        'Target muscle %s not in dataset.', fit.muscleNames{m});
end
act = ds.activation(1:nRows, actCols);

% ---- group bookkeeping ---------------------------------------------------
labels = fit.options.groupLabels(:);
nGroups = numel(labels);
grpMask = cell(nGroups, 1);
grpBeta = cell(nGroups, 1);
grpBias = cell(nGroups, 1);
grpMaskMat = cell(nGroups, 1);
for g = 1:nGroups
    lab = labels{g};
    maskField = [lab 'Mask'];
    if isfield(fit.phase, maskField)
        grpMask{g} = logical(fit.phase.(maskField)(:));
    elseif isfield(fit.phase, lab)
        grpMask{g} = logical(fit.phase.(lab)(:));
    else
        error('diagnose:groupNotInFit', ...
            ['fit.phase has neither "%s" nor "%s". The diagnostics must be ', ...
             'updated for the new group layout before they can be trusted.'], ...
            maskField, lab);
    end
    assert(numel(grpMask{g}) == nRows, 'diagnose:groupMaskSize', ...
        'fit.phase.%s has %d entries, expected %d.', lab, numel(grpMask{g}), nRows);
    gi = find(arrayfun(@(x) strcmp(x.label, lab), lasso.groups), 1);
    assert(~isempty(gi), 'diagnose:groupNotInController', ...
        'Controller has no group labelled "%s".', lab);
    grpBeta{g} = lasso.groups(gi).beta;
    grpBias{g} = lasso.groups(gi).bias(:);
    grpMaskMat{g} = logical(lasso.groups(gi).mask);
    assert(isequal(size(grpBeta{g}), [nFeat, nMus]), 'diagnose:betaSize', ...
        'Controller beta for "%s" is %s, expected %dx%d.', ...
        lab, mat2str(size(grpBeta{g})), nFeat, nMus);
end
if isfield(lasso, 'muscleGroupAssign') && ~isempty(lasso.muscleGroupAssign)
    groupAssign = logical(lasso.muscleGroupAssign);
else
    groupAssign = true(nMus, nGroups);
end
if ~isequal(size(groupAssign), [nMus, nGroups])
    error('diagnose:badGroupAssign', ...
        'muscleGroupAssign must be %d x %d.', nMus, nGroups);
end
% refit coefficients stored in fit must equal the controller's beta/bias
maxDiffBeta = 0;
for g = 1:nGroups
    maxDiffBeta = max(maxDiffBeta, max(abs(fit.Beta_refit.(labels{g}) - grpBeta{g}), [], 'all'));
end

rep{end+1} = '';
rep{end+1} = '[1] consistency checks';
rep{end+1} = sprintf('  design rows            : %d  (dataset %d rows, delaySteps = %d)', nRows, nT, delay);
rep{end+1} = sprintf('  features / targets     : %d / %d', nFeat, nMus);
rep{end+1} = sprintf('  max |X_rebuilt - fit.X|  : %.3e   (text round-trip of the .sto, expect <= 1e-8)', maxDiffX);
rep{end+1} = sprintf('  max |w_rebuilt - fit.w|  : %.3e   (must be 0)', maxDiffW);
rep{end+1} = sprintf('  max |beta_ctrl - beta_refit| : %.3e', maxDiffBeta);
rep{end+1} = sprintf('  groups                 : %s', strjoin(labels, ', '));
for g = 1:nGroups
    rep{end+1} = sprintf('    %-8s states [%s]  rows %d  (valid %d)', labels{g}, ...
        strjoin(string(fit.options.groupPhases{g}), ' '), nnz(grpMask{g}), nnz(grpMask{g} & valid));
end
if maxDiffX > 1e-6 || maxDiffW > 1e-9
    warning('diagnose:rebuildMismatch', ...
        'Rebuilt design matrix or weights differ from fit (%.3e / %.3e).', maxDiffX, maxDiffW);
end

%% ===================== 2. inverse-dynamics check =========================
invRows = {};
for g = 1:nGroups
    idx = grpMask{g} & valid;
    for m = 1:nMus
        if ~groupAssign(m, g), continue; end
        fCol = find(strcmp(srcOf, fit.muscleNames{m}) & strcmp(typeOf, 'force'), 1);
        lCol = find(strcmp(srcOf, fit.muscleNames{m}) & strcmp(typeOf, 'length'), 1);
        a = act(idx, m); f = Xrec(idx, fCol); l = Xrec(idx, lCol);
        u = fit.Y(idx, m); ww = w(idx);
        cEff = wslope(a, f, ww);
        bMulti = wls([a, l, ones(numel(a), 1)], f, ww);
        cL = bMulti(2);
        univF = wslope(f, u, ww);
        univA = wslope(a, u, ww);
        KF = grpBeta{g}(fCol, m);
        KL = grpBeta{g}(lCol, m);
        invRows(end+1, :) = {labels{g}, fit.muscleNames{m}, nnz(idx), cEff, ...
            1 / cEff, KF, KF * cEff, univF, univA, cL, -KF * cL, KL, ...
            grpMaskMat{g}(fCol, m), grpMaskMat{g}(lCol, m)}; %#ok<AGROW>
    end
end
invTbl = cell2table(invRows, 'VariableNames', ...
    {'group', 'target', 'n_rows', 'c_eff', 'inv_c_eff', 'K_F_identified', ...
     'K_F_times_c_eff', 'univariate_slope_u_on_fATN', 'univariate_slope_u_on_activation', ...
     'c_l', 'predicted_K_L', 'K_L_identified', 'self_force_selected', 'self_length_selected'});
writetable(invTbl, fullfile(outDir, 'inverse_dynamics.csv'));

hasF = invTbl.self_force_selected;
KFv = invTbl.K_F_identified(hasF);
invC = invTbl.inv_c_eff(hasF);
uniF = invTbl.univariate_slope_u_on_fATN(hasF);
relDev = abs(KFv - invC) ./ abs(invC);
relDevUni = abs(KFv - uniF) ./ abs(uniF);
rep{end+1} = '';
rep{end+1} = '[2] inverse-dynamics check  (c_eff = d fATN / d activation within the group)';
rep{end+1} = sprintf('  self-force connections  : %d / %d', nnz(hasF), height(invTbl));
rep{end+1} = sprintf('  corr(K_F, 1/c_eff)      : %.3f', corr_safe(KFv, invC));
rep{end+1} = sprintf('  median |K_F - 1/c| / (1/c) : %.3f', median(relDev));
rep{end+1} = sprintf('  corr(K_F, univariate slope u~fATN) : %.3f', corr_safe(KFv, uniF));
rep{end+1} = sprintf('  median |K_F - univ| / |univ|       : %.3f', median(relDevUni));
rep{end+1} = sprintf('  K_F range %.3f .. %.3f ; 1/c_eff range %.3f .. %.3f', ...
    min(KFv), max(KFv), min(invC), max(invC));
rep{end+1} = '  per-connection detail: diagnostics/inverse_dynamics.csv';

%% ===================== 3. gain scale =====================================
gsRows = {};
sX = fit.featureScaling.sX(:);
for g = 1:nGroups
    idx = grpMask{g} & valid;
    for m = 1:nMus
        sel = find(grpMaskMat{g}(:, m));
        for ii = 1:numel(sel)
            f = sel(ii);
            K = grpBeta{g}(f, m);
            x = Xrec(idx, f);
            if strcmp(typeOf{f}, 'pelvis')
                cat = 'pelvis';
            elseif strcmp(srcOf{f}, fit.muscleNames{m})
                cat = ['self_' typeOf{f}];
            else
                cat = ['cross_' typeOf{f}];
            end
            sg = wstd(x, w(idx));
            mg = wmean(x, w(idx));
            gsRows(end+1, :) = {labels{g}, fit.muscleNames{m}, featNames{f}, cat, ...
                K, sX(f), K * sX(f), sg, mg, abs(K) * sg, K * mg}; %#ok<AGROW>
        end
    end
end
gsTbl = cell2table(gsRows, 'VariableNames', ...
    {'group', 'target', 'feature', 'category', 'K_physical', 'sigma_global', ...
     'beta_standardised', 'sigma_in_group', 'mean_in_group', 'contribution_std', 'contribution_mean'});
writetable(gsTbl, fullfile(outDir, 'gain_scale.csv'));

rep{end+1} = '';
rep{end+1} = '[3] gain scale  (the L1 penalty sees beta_standardised = K * sigma_global)';
rep{end+1} = sprintf('  selected gains        : %d', height(gsTbl));
rep{end+1} = sprintf('  |K| range             : %.3f .. %.3f', min(abs(gsTbl.K_physical)), max(abs(gsTbl.K_physical)));
rep{end+1} = sprintf('  |beta_std| range      : %.4f .. %.4f', min(abs(gsTbl.beta_standardised)), max(abs(gsTbl.beta_standardised)));
rep{end+1} = sprintf('  corr(|K|, |beta_std|) : %.3f', corr_safe(abs(gsTbl.K_physical), abs(gsTbl.beta_standardised)));
[~, iMaxK] = max(abs(gsTbl.K_physical));
rep{end+1} = sprintf('  largest |K|           : %s -> %s (%s): K = %.3f, sigma_in_group = %.4f, beta_std = %.4f, contribution_std = %.4f', ...
    gsTbl.target{iMaxK}, gsTbl.feature{iMaxK}, gsTbl.group{iMaxK}, gsTbl.K_physical(iMaxK), ...
    gsTbl.sigma_in_group(iMaxK), gsTbl.beta_standardised(iMaxK), gsTbl.contribution_std(iMaxK));
rep{end+1} = '  full table: diagnostics/gain_scale.csv';

%% ===================== 4. effective penalty ==============================
epRows = {};
for g = 1:nGroups
    lab = labels{g};
    Q = fit.penaltyMatrix{g};
    for m = 1:nMus
        if ~groupAssign(m, g), continue; end
        for f = 1:nFeat
            bOLS = fit.beta_OLS.(lab)(f, m);
            wAdapt = fit.W.(lab)(f, m);
            q = Q(f, m);
            if strcmp(typeOf{f}, 'pelvis')
                cat = 'pelvis';
            elseif strcmp(srcOf{f}, fit.muscleNames{m})
                cat = ['self_' typeOf{f}];
            else
                cat = ['cross_' typeOf{f}];
            end
            epRows(end+1, :) = {lab, fit.muscleNames{m}, featNames{f}, cat, ...
                bOLS, abs(bOLS) * sX(f), wAdapt, q, wAdapt * q}; %#ok<AGROW>
        end
    end
end
epTbl = cell2table(epRows, 'VariableNames', ...
    {'group', 'target', 'feature', 'category', 'beta_OLS_physical', ...
     'abs_beta_OLS_standardised', 'adaptive_weight', 'prior_weight', 'effective_penalty'});
writetable(epTbl, fullfile(outDir, 'effective_penalty.csv'));

rep{end+1} = '';
rep{end+1} = '[4] effective L1 penalty = adaptive_weight * prior_weight';
cats = {'self_length', 'self_force', 'cross_length', 'cross_force', 'pelvis'};
rep{end+1} = sprintf('  %-14s %10s %10s %10s %10s %10s', 'category', 'min', 'median', 'max', 'w>100', 'n');
for ci = 1:numel(cats)
    sel = strcmp(epTbl.category, cats{ci});
    if ~any(sel), continue; end
    e = epTbl.effective_penalty(sel);
    rep{end+1} = sprintf('  %-14s %10.1f %10.1f %10.1f %10d %10d', cats{ci}, ...
        min(e), median(e), max(e), nnz(epTbl.adaptive_weight(sel) > 100), nnz(sel));
end
rep{end+1} = sprintf('  adaptive weight range : %.3g .. %.3g   (gamma = %g, epsilonOLS = %g, no clipping)', ...
    min(epTbl.adaptive_weight), max(epTbl.adaptive_weight), fit.options.gamma, fit.options.epsilonOLS);
rep{end+1} = '  full table: diagnostics/effective_penalty.csv';

%% ===================== 5. per-state error =================================
psRows = {};
states = unique(stateT(valid))';
for si = 1:numel(states)
    s = states(si);
    rows = (stateT == s) & valid;
    for m = 1:nMus
        cand = find(groupAssign(m, :) & cellfun(@(ph) any(ph == s), fit.options.groupPhases));
        if numel(cand) == 1
            g = cand;
        else
            g = nan;
        end
        y = fit.Y(rows, m); yp = fit.YPred_refit(rows, m); ww = w(rows);
        sse = sum(ww .* (y - yp).^2);
        if ~isnan(g)
            gRows = grpMask{g} & valid;
            sseGroup = sum(w(gRows) .* (fit.Y(gRows, m) - fit.YPred_refit(gRows, m)).^2);
            share = sse / max(sseGroup, eps);
        else
            share = nan;
        end
        psRows(end+1, :) = {s, g, fit.muscleNames{m}, nnz(rows), ...
            sqrt(sse / max(sum(ww), eps)), mean(y), ...
            mean(contactR(rows)), mean(doubleSupport(rows)), share}; %#ok<AGROW>
    end
end
psTbl = cell2table(psRows, 'VariableNames', ...
    {'state', 'group_index', 'target', 'n_rows', 'rmse', 'mean_excitation', ...
     'contact_fraction', 'double_support_fraction', 'sse_share_in_group'});
writetable(psTbl, fullfile(outDir, 'per_state_rmse.csv'));

rep{end+1} = '';
rep{end+1} = '[5] identified-controller error per gait state';
for si = 1:numel(states)
    s = states(si);
    sel = psTbl.state == s;
    rep{end+1} = sprintf('  state %d : rows %4d  mean RMSE %.4f  contact %.2f  double support %.2f', ...
        s, psTbl.n_rows(find(sel, 1)), mean(psTbl.rmse(sel)), ...
        psTbl.contact_fraction(find(sel, 1)), psTbl.double_support_fraction(find(sel, 1)));
end
rep{end+1} = '  per muscle and state: diagnostics/per_state_rmse.csv';

%% ===================== 6. identifiability ================================
onsets = ds.phase.eventsR(:);
nCyc = max(numel(onsets) - 1, 0);
phi = nan(nT, 1);
for i = 1:numel(onsets) - 1
    a = onsets(i); b = onsets(i + 1);
    phi(a:(b - 1)) = (0:(b - a - 1))' / (b - a);
end
tFrame = (1:nRows)' + delay;
phiF = phi(1:nRows);
phiT = phi(tFrame);
cyc = zeros(nRows, 1);
for i = 1:numel(onsets) - 1
    cyc(tFrame >= onsets(i) & tFrame < onsets(i + 1)) = i;
end
okF = valid & isfinite(phiF);
okT = valid & isfinite(phiT);

ifRows = {};
for f = 1:nFeat
    ifRows(end+1, :) = {featNames{f}, typeOf{f}, srcOf{f}, ...
        wr2(fourier_basis(phiF(okF), 4), Xrec(okF, f), w(okF)), ...
        wr2(fourier_basis(phiF(okF), 8), Xrec(okF, f), w(okF)), ...
        wr2(fourier_basis(phiF(okF), 12), Xrec(okF, f), w(okF))}; %#ok<AGROW>
end
ifTbl = cell2table(ifRows, 'VariableNames', ...
    {'feature', 'type', 'source', 'r2_harm4', 'r2_harm8', 'r2_harm12'});
writetable(ifTbl, fullfile(outDir, 'identifiability_features.csv'));

itRows = {};
residSD = zeros(nMus, 1); totalSD = zeros(nMus, 1);
for m = 1:nMus
    y = fit.Y(:, m);
    itRows(end+1, :) = {fit.muscleNames{m}, ...
        wr2(fourier_basis(phiT(okT), 4), y(okT), w(okT)), ...
        wr2(fourier_basis(phiT(okT), 8), y(okT), w(okT)), ...
        wr2(fourier_basis(phiT(okT), 12), y(okT), w(okT))}; %#ok<AGROW>
    res = nan(nRows, 1);
    for i = 1:nCyc
        rows = find(cyc == i & valid);
        others = find(cyc ~= i & cyc > 0 & valid);
        if numel(rows) < 5 || numel(others) < 20, continue; end
        [binC, binM] = phase_mean_waveform(phiT(others), y(others), w(others), 101);
        res(rows) = y(rows) - interp1(binC, binM, phiT(rows), 'linear', 'extrap');
    end
    okR = valid & isfinite(res);
    residSD(m) = wstd(res(okR), w(okR));
    totalSD(m) = wstd(y(okR), w(okR));   % same rows, so the ratio is comparable
end
itTbl = cell2table(itRows, 'VariableNames', {'target', 'r2_harm4', 'r2_harm8', 'r2_harm12'});
writetable(itTbl, fullfile(outDir, 'identifiability_targets.csv'));

rep{end+1} = '';
rep{end+1} = '[6] identifiability / degeneracy';
rep{end+1} = sprintf('  gait cycles            : %d   mean period %.3f s', nCyc, ...
    mean(diff(ds.time(onsets))));
rep{end+1} = sprintf('  feature R^2 on 8 phase harmonics : %.3f .. %.3f (median %.3f)', ...
    min(ifTbl.r2_harm8), max(ifTbl.r2_harm8), median(ifTbl.r2_harm8));
rep{end+1} = sprintf('  target  R^2 on 8 phase harmonics : %.3f .. %.3f (median %.3f)', ...
    min(itTbl.r2_harm8), max(itTbl.r2_harm8), median(itTbl.r2_harm8));
rep{end+1} = sprintf('  residual SD after leave-one-cycle-out phase-mean waveform : %.3f .. %.3f of total SD', ...
    min(residSD ./ totalSD), max(residSD ./ totalSD));
svdInfo = struct();
for gi = 1:(nGroups + 1)
    if gi == 1
        rows = valid; nm = 'all';
    else
        rows = grpMask{gi - 1} & valid; nm = labels{gi - 1};
    end
    sv = svd(fit.X_std(rows, :));   % one output -> singular values, descending
    varShare = cumsum(sv.^2) / sum(sv.^2);
    svdInfo.(nm) = struct('cond', sv(1) / sv(end), 'top3', varShare(3), 'top5', varShare(5), 'minSV', sv(end));
    rep{end+1} = sprintf('  X_std %-7s : cond %8.1f   var in top 3 PCs %5.1f%%   top 5 %5.1f%%   min sv %.4f', ...
        nm, svdInfo.(nm).cond, 100 * svdInfo.(nm).top3, 100 * svdInfo.(nm).top5, svdInfo.(nm).minSV);
end

%% ===================== 7. baseline comparison ============================
bcRows = {};
for g = 1:nGroups
    idx = grpMask{g} & valid;
    for m = 1:nMus
        if ~groupAssign(m, g), continue; end
        fCol = find(strcmp(srcOf, fit.muscleNames{m}) & strcmp(typeOf, 'force'), 1);
        lCol = find(strcmp(srcOf, fit.muscleNames{m}) & strcmp(typeOf, 'length'), 1);
        y = fit.Y(idx, m); ww = w(idx);
        a = act(idx, m); f = Xrec(idx, fCol); l = Xrec(idx, lCol);
        rId = wrmse(fit.YPred_refit(idx, m), y, ww);
        rA  = wrmse(clip_c(wls_pred([a, ones(numel(a), 1)], y, ww), cFloor), y, ww);
        rF  = wrmse(clip_c(wls_pred([f, ones(numel(f), 1)], y, ww), cFloor), y, ww);
        rFL = wrmse(clip_c(wls_pred([f, l, ones(numel(f), 1)], y, ww), cFloor), y, ww);
        bcRows(end+1, :) = {labels{g}, fit.muscleNames{m}, nnz(grpMaskMat{g}(:, m)), ...
            rId, rA, rF, rFL}; %#ok<AGROW>
    end
end
bcTbl = cell2table(bcRows, 'VariableNames', ...
    {'group', 'target', 'nnz', 'rmse_identified', 'rmse_u_on_own_activation', ...
     'rmse_u_on_own_fATN', 'rmse_u_on_own_fATN_and_lCEN'});
writetable(bcTbl, fullfile(outDir, 'baseline_comparison.csv'));

rep{end+1} = '';
rep{end+1} = '[7] information content: identified model vs trivial baselines (weighted RMSE)';
rep{end+1} = sprintf('  identified sparse model          : %.4f', mean(bcTbl.rmse_identified));
rep{end+1} = sprintf('  u ~ own activation   (2 params) : %.4f', mean(bcTbl.rmse_u_on_own_activation));
rep{end+1} = sprintf('  u ~ own fATN         (2 params) : %.4f', mean(bcTbl.rmse_u_on_own_fATN));
rep{end+1} = sprintf('  u ~ own fATN + lCEN  (3 params) : %.4f', mean(bcTbl.rmse_u_on_own_fATN_and_lCEN));
nBetterA = nnz(bcTbl.rmse_u_on_own_activation < bcTbl.rmse_identified);
rep{end+1} = sprintf('  tasks where u ~ own activation beats the identified model : %d / %d', ...
    nBetterA, height(bcTbl));
rep{end+1} = '  per task: diagnostics/baseline_comparison.csv';

%% ===================== 8. structure summary ==============================
nSelfF = 0; nSelfL = 0; nNegSelfL = 0; nCross = 0; nPelvis = 0;
for g = 1:nGroups
    for m = 1:nMus
        for f = 1:nFeat
            if ~grpMaskMat{g}(f, m), continue; end
            isSelf = strcmp(srcOf{f}, fit.muscleNames{m});
            if strcmp(typeOf{f}, 'pelvis')
                nPelvis = nPelvis + 1;
            elseif isSelf && strcmp(typeOf{f}, 'force')
                nSelfF = nSelfF + 1;
            elseif isSelf && strcmp(typeOf{f}, 'length')
                nSelfL = nSelfL + 1;
                if grpBeta{g}(f, m) < 0, nNegSelfL = nNegSelfL + 1; end
            else
                nCross = nCross + 1;
            end
        end
    end
end
nBias = nGroups * nMus;
nGain = nSelfF + nSelfL + nCross + nPelvis;

rep{end+1} = '';
rep{end+1} = '[8] structure summary';
rep{end+1} = sprintf('  self force   : %2d / %d', nSelfF, nGroups * nMus);
rep{end+1} = sprintf('  self length  : %2d / %d   (negative: %d)', nSelfL, nGroups * nMus, nNegSelfL);
rep{end+1} = sprintf('  cross muscle : %2d', nCross);
rep{end+1} = sprintf('  pelvis       : %2d', nPelvis);
rep{end+1} = sprintf('  gains %d + biases %d = %d free parameters', nGain, nBias, nGain + nBias);
rep{end+1} = sprintf('  self-feedback share of gains : %.1f%%', 100 * (nSelfF + nSelfL) / max(nGain, 1));
rep{end+1} = sprintf('  mean refit RMSE (full data)  : %.4f', mean(fit.RMSE_refit_full));

%% ===================== 9. figures =======================================
figFiles = {};
if makeFigures
    try
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 720 620]);
        hold on; grid on;
        cols = lines(nGroups);
        h = gobjects(nGroups + 1, 1);
        lim = [0, max([invC; KFv]) * 1.08];
        h(nGroups + 1) = plot(lim, lim, 'k--', 'LineWidth', 1.0);
        for g = 1:nGroups
            sel = hasF & strcmp(invTbl.group, labels{g});
            h(g) = scatter(invTbl.inv_c_eff(sel), invTbl.K_F_identified(sel), 46, ...
                cols(g, :), 'filled');
        end
        for r = 1:height(invTbl)
            if ~invTbl.self_force_selected(r), continue; end
            text(invTbl.inv_c_eff(r) + 0.02, invTbl.K_F_identified(r) + 0.02, ...
                sprintf('%s/%s', erase(invTbl.target{r}, '_r'), invTbl.group{r}), ...
                'FontSize', 7);
        end
        xlim(lim); ylim(lim);
        xlabel('1 / c_{eff}   (c_{eff} = d fATN / d activation)');
        ylabel('identified self-force gain K_F');
        title(sprintf('Self-force gain vs inverse muscle gain (median rel. dev. %.0f%%)', 100 * median(relDev)));
        legend(h, [labels; {'y = x'}], 'Location', 'northwest');
        f1 = fullfile(outDir, 'inverse_dynamics_scatter.png');
        save_figure(fig, f1); close(fig);
        figFiles{end+1} = f1; %#ok<AGROW>
    catch ME
        warning('diagnose:figureFailed', 'Scatter figure failed: %s', ME.message);
    end
    try
        fig = figure('Visible', 'off', 'Color', 'w', 'Position', [80 80 720 460]);
        med = zeros(numel(cats), 1);
        for ci = 1:numel(cats)
            sel = strcmp(epTbl.category, cats{ci});
            if any(sel)
                med(ci) = median(log10(epTbl.effective_penalty(sel)));
            else
                med(ci) = nan;
            end
        end
        bar(med);
        set(gca, 'XTick', 1:numel(cats), 'XTickLabel', strrep(cats, '_', ' '));
        ylabel('median log_{10}(effective L1 penalty)');
        title('Effective L1 penalty by feature category');
        grid on;
        f2 = fullfile(outDir, 'effective_penalty.png');
        save_figure(fig, f2); close(fig);
        figFiles{end+1} = f2; %#ok<AGROW>
    catch ME
        warning('diagnose:figureFailed', 'Penalty figure failed: %s', ME.message);
    end
end

%% ===================== 10. report =======================================
rep{end+1} = '';
rep{end+1} = '=====================================================================';
repText = strjoin(rep, newline);
reportFile = fullfile(outDir, 'structure_diagnostics.txt');
fid = fopen(reportFile, 'w');
assert(fid > 0, 'diagnose:reportFailed', 'Cannot write %s', reportFile);
fprintf(fid, '%s\n', repText);
fclose(fid);
fprintf('%s\n', repText);

out = struct();
out.outDir = outDir;
out.reportFile = reportFile;
out.inverseDynamics = invTbl;
out.gainScale = gsTbl;
out.effectivePenalty = epTbl;
out.perState = psTbl;
out.identifiabilityFeatures = ifTbl;
out.identifiabilityTargets = itTbl;
out.baselineComparison = bcTbl;
out.svd = svdInfo;
out.figures = figFiles;
out.consistency = struct('maxDiffX', maxDiffX, 'maxDiffW', maxDiffW, 'maxDiffBeta', maxDiffBeta);
out.summary = struct('nSelfForce', nSelfF, 'nSelfLength', nSelfL, 'nNegSelfLength', nNegSelfL, ...
    'nCross', nCross, 'nPelvis', nPelvis, 'nGain', nGain, 'nBias', nBias, ...
    'medianRelDevKF', median(relDev), 'corrKFvsInvC', corr_safe(KFv, invC));
end

%% ======================= local helpers ==================================
function v = pick(opts, field, def)
if isfield(opts, field) && ~isempty(opts.(field))
    v = opts.(field);
else
    v = def;
end
end

function b = wls(A, y, w)
sw = sqrt(max(w, 0));
b = (A .* sw) \ (y .* sw);
end

function s = wslope(x, y, w)
b = wls([x, ones(numel(x), 1)], y, w);
s = b(1);
end

function p = wls_pred(A, y, w)
b = wls(A, y, w);
p = A * b;
end

function y = clip_c(x, c)
y = max(x, c);
end

function m = wmean(x, w)
m = sum(w .* x) / max(sum(w), eps);
end

function s = wstd(x, w)
m = wmean(x, w);
s = sqrt(sum(w .* (x - m).^2) / max(sum(w), eps));
end

function r = wrmse(pred, y, w)
r = sqrt(sum(w .* (y - pred).^2) / max(sum(w), eps));
end

function r2 = wr2(B, y, w)
b = wls(B, y, w);
res = y - B * b;
sse = sum(w .* res.^2);
sst = sum(w .* (y - wmean(y, w)).^2);
r2 = 1 - sse / max(sst, eps);
end

function r = corr_safe(a, b)
a = a(:); b = b(:);
ok = isfinite(a) & isfinite(b);
if nnz(ok) < 3 || std(a(ok)) == 0 || std(b(ok)) == 0
    r = nan;
else
    C = corrcoef(a(ok), b(ok));
    r = C(1, 2);
end
end

function B = fourier_basis(ph, nh)
B = ones(numel(ph), 1);
for h = 1:nh
    B = [B, cos(2 * pi * h * ph), sin(2 * pi * h * ph)]; %#ok<AGROW>
end
end

function [centers, means] = phase_mean_waveform(ph, y, w, nBins)
edges = linspace(0, 1, nBins + 1);
centers = 0.5 * (edges(1:end-1) + edges(2:end));
means = nan(1, nBins);
for b = 1:nBins
    sel = ph >= edges(b) & ph < edges(b + 1);
    if any(sel)
        means(b) = sum(w(sel) .* y(sel)) / max(sum(w(sel)), eps);
    end
end
ok = isfinite(means);
centers = centers(ok); means = means(ok);
end

function save_figure(fig, file)
try
    exportgraphics(fig, file, 'Resolution', 150);
catch
    print(fig, file, '-dpng', '-r150');
end
end
