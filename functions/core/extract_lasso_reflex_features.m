function A = extract_lasso_reflex_features(modelInfo, side, frameIndex)
% Name: extract_lasso_reflex_features
% Description: Build the 1×20 feature row vector for one leg side.
%   Feature order (20 elements):
%     1-9   : normalized fiber length  of 9 same-side muscles
%     10-18 : normalized MTU force     of 9 same-side muscles
%     19    : pelvis tilt angle
%     20    : pelvis tilt angular velocity
%
%   Hip / knee / ankle angles and velocities are NOT features: the SCONE
%   teacher controller (H0918RS2v3.scone) uses no DofReflex on those DOFs,
%   only on pelvis_tilt, so those columns were removed from the whole
%   pipeline (26 -> 20).
%
%   All joint angles/velocities reuse the same stateMap indexing and sign
%   conventions as the original cal_muscle_excitation / compute_leg_excitation.
%
% Input:
%   modelInfo  – ModelInfo handle object
%   side       – 'right' or 'left'
%   frameIndex – current frame index (1-based)

validatestring(side, {'right', 'left'});

nMusPerSide = 9;
if strcmp(side, 'right')
    muscleIdx = 1:nMusPerSide;
else
    muscleIdx = (nMusPerSide+1):(2*nMusPerSide);
end

% ---- muscle-level features (indices 1-18) ----
fiberLen = modelInfo.dy.muscle.lCEN(muscleIdx, frameIndex);
mtuForce = modelInfo.dy.muscle.fATN(muscleIdx, frameIndex);

% ---- pelvis kinematics (indices 19-20) ----
% Reuse the exact same indexing from the old cal_muscle_excitation
map = modelInfo.st.model.map;

if frameIndex == 1
    % Use initPoseMap (dofNames-based) — NOT st.model.map (.osim-based) —
    % because initPose is indexed by dofNames order.
    initPoseMap = modelInfo.st.model.initPoseMap;
    initPose = modelInfo.st.model.initPose;
    pelvisTilt  = initPose(initPoseMap('pelvis_tilt/value'));
    pelvisTiltV = initPose(initPoseMap('pelvis_tilt/speed'));
else
    sh = modelInfo.dy.labelHistory;
    pelvisTilt  = sh(map('pelvis_tilt/value'), frameIndex - 1);
    pelvisTiltV = sh(map('pelvis_tilt/speed'), frameIndex - 1);
end

% ---- assemble 1×20 row vector ----
A = [fiberLen(:)', mtuForce(:)', pelvisTilt, pelvisTiltV];

% ---- validation ----
assert(isequal(size(A), [1, 20]), 'Feature vector must be 1×20.');
assert(all(isfinite(A)), 'Feature vector contains non-finite values.');

end
