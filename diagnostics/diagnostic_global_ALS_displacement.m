% =========================================================
% DIAGNOSTIC - COMBINED GLOBAL ALS REGISTRATION DISPLACEMENT
%
% Includes:
%   1. Initial anchor relocation
%   2. Optimized rotation
%   3. Optimized translation
%
% Evaluates displacement relative to the original ALS
% coordinates of the reference survey.
%
% No ALS grids loaded or modified.
% =========================================================

clear; clc;

projectDir = fileparts(fileparts(mfilename('fullpath')));

S = load(fullfile(projectDir,'processed', ...
    'ALS_transformations.mat'));

A = double(S.anchor_points);
rot = double(S.best_rot(:));
shift = double(S.best_shift)*0.5;

N = size(A,1);
ref = S.ref_idx;

% Sample the 5 x 5 km registered domain every 10 m
[X,Y] = meshgrid(-2500:10:2500);

P = [X(:),Y(:)];

meanOffset   = nan(N,1);
medianOffset = nan(N,1);
maxOffset    = nan(N,1);
rmsOffset    = nan(N,1);

for k = 1:N

    % MATLAB image rotation convention
    R = [cosd(rot(k)), sind(rot(k)); ...
        -sind(rot(k)), cosd(rot(k))];

    % Recover original coordinates of each registered point
    rawXY = (P-shift(k,:))*R + A(k,:);

    % Equivalent coordinates in the original reference scan
    refXY = P + A(ref,:);

    % Combined displacement magnitude
    D = vecnorm(rawXY-refXY,2,2);

    meanOffset(k)   = mean(D);
    medianOffset(k) = median(D);
    maxOffset(k)    = max(D);
    rmsOffset(k)    = sqrt(mean(D.^2));

end

% =========================================================
% PER-SURVEY RESULTS
% =========================================================

T = table(S.scan_times(:), ...
    rot, meanOffset, medianOffset, rmsOffset, maxOffset, ...
    'VariableNames',{'Date','Rotation_deg', ...
    'MeanOffset_m','MedianOffset_m', ...
    'RMSOffset_m','MaxOffset_m'});

disp(T)

% =========================================================
% SUMMARY STATISTICS
% =========================================================

idxAll = true(N,1);
idxAll(ref) = false;

idxRegular = idxAll;
idxRegular(1) = false;

groups = {idxAll,idxRegular};

labels = {'ALL NON-REFERENCE SURVEYS', ...
          'EXCLUDING 02 OCTOBER'};

for g = 1:numel(groups)

    idx = groups{g};

    fprintf('\n%s\n',labels{g});
    fprintf('Number of surveys: %d\n',nnz(idx));

    fprintf('Mean spatial displacement:   %.2f m\n', ...
        mean(meanOffset(idx)));

    fprintf('Median of survey means:      %.2f m\n', ...
        median(meanOffset(idx)));

    fprintf('Mean spatial median:         %.2f m\n', ...
        mean(medianOffset(idx)));

    fprintf('Maximum spatial displacement: %.2f m\n', ...
        max(maxOffset(idx)));

    fprintf('Mean absolute rotation:      %.2f deg\n', ...
        mean(abs(rot(idx))));

    fprintf('Median absolute rotation:    %.2f deg\n', ...
        median(abs(rot(idx))));

end