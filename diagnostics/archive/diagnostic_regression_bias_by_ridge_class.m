
%% DIAGNOSTIC: LORO PREDICTION BIAS BY RIDGE CLASS
%
% Purpose:
% Test whether the pooled W/H + seasonal-date regression
% systematically overpredicts or underpredicts accumulation
% for particular ridge groups.
%
% Groups based on INITIAL sail height:
%   1. FYI H < 1 m
%   2. FYI H >= 1 m
%   3. SYI
%
% All predictions are genuinely out-of-ridge:
% each physical ridge is excluded when predicting it.
%
% No files are saved or modified.
% No figures are created.

clear;
clc;

%% 1. Paths and loading

projectDir = fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile(projectDir, ...
    'processed','ridge_width_corrected.mat');

assert(isfile(inputFile), ...
    'Cannot find %s',inputFile);

A = load(inputFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

%% 2. Reproduce the original A11 observation selection

required = {'RidgeID','SeasonDay','WH_min', ...
    'Snow30_cm','QCpass','IceType', ...
    'W_min_m','H_A35_m','AgeDays', ...
    'DateNum','WH_A35','ScanIndex'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Missing expected fields in tracked dataset.');

valid = logical(T.QCpass) & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & ...
    isfinite(T.WH_min) & T.WH_min>0 & ...
    isfinite(T.WH_A35) & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.Snow30_cm) & ...
    isfinite(T.SeasonDay) & ...
    isfinite(T.AgeDays) & ...
    isfinite(T.DateNum);

T = T(valid,:);

ids0 = unique(T.RidgeID);
keep = false(height(T),1);

for k = 1:numel(ids0)
    ii = T.RidgeID==ids0(k);
    if nnz(ii)>=2
        keep(ii)=true;
    end
end

T = sortrows(T(keep,:), ...
    {'RidgeID','DateNum','ScanIndex'});

ridge = double(T.RidgeID(:));
ids = unique(ridge);
nR = numel(ids);
nObs = height(T);

assert(nObs==385 && nR==43, ...
    'Expected 385 observations from 43 ridges.');

%% 3. Predictor and response variables

t = double(T.SeasonDay(:))/100;
wh = double(T.WH_min(:));
y = double(T.Snow30_cm(:));

X = [ones(nObs,1),t,wh];

ice = string(T.IceType);

%% 4. Classify ridges by INITIAL height
%
% Use the first valid observation of each ridge.
% This follows the initial-height grouping, rather
% than switching classes as sail height changes.

groupNames = [
    "FYI < 1 m"
    "FYI >= 1 m"
    "SYI"
];

ridgeGroup = nan(nR,1);
initialH = nan(nR,1);
ridgeN = nan(nR,1);

for k = 1:nR

    ii = find(ridge==ids(k));

    ridgeN(k) = numel(ii);

    % Already sorted chronologically
    first = ii(1);

    initialH(k) = double(T.H_A35_m(first));

    thisIce = upper(strtrim(ice(first)));

    if thisIce=="FYI"

        if initialH(k)<1
            ridgeGroup(k)=1;
        else
            ridgeGroup(k)=2;
        end

    elseif thisIce=="SYI"

        ridgeGroup(k)=3;

    else

        error('Unknown ice type for ridge %d',ids(k));

    end
end

%% 5. Leave-one-ridge-out predictions
%
% Fit the pooled OLS model to the OTHER ridges.
%
% Do not fit separate class models:
% the question is whether the existing pooled
% regression is biased for any ridge class.

yhat = nan(nObs,1);

for k = 1:nR

    test = ridge==ids(k);
    train = ~test;

    beta = X(train,:)\y(train);

    yhat(test) = X(test,:)*beta;

end

assert(all(isfinite(yhat)), ...
    'Some LORO predictions are not finite.');

residual = yhat-y;

% Positive residual = overprediction
% Negative residual = underprediction

%% 6. Calculate ridge-level diagnostics

ridgeBias = nan(nR,1);
ridgeRMSE = nan(nR,1);
ridgeMAE = nan(nR,1);
ridgeMeanObs = nan(nR,1);
ridgeMeanPred = nan(nR,1);

for k = 1:nR

    ii = ridge==ids(k);

    e = residual(ii);

    ridgeBias(k) = mean(e);

    ridgeRMSE(k) = sqrt(mean(e.^2));

    ridgeMAE(k) = mean(abs(e));

    ridgeMeanObs(k) = mean(y(ii));
    ridgeMeanPred(k) = mean(yhat(ii));

end

%% 7. Overall ridge-balanced performance

% Each ridge receives equal total weight,
% regardless of its number of observations.

w = zeros(nObs,1);

for k = 1:nR

    ii = ridge==ids(k);

    w(ii) = 1/(nR*nnz(ii));

end

yMean = sum(w.*y);

SSE = sum(w.*residual.^2);
SST = sum(w.*(y-yMean).^2);

R2 = 1-SSE/SST;
RMSE = sqrt(SSE);
bias = sum(w.*residual);

fprintf('\n');
fprintf('============================================\n');
fprintf('LORO BIAS BY RIDGE CLASS\n');
fprintf('============================================\n');

fprintf('Observations: %d\n',nObs);
fprintf('Ridges:       %d\n',nR);

fprintf('\nPOOLED RIDGE-BALANCED VALIDATION\n');

fprintf('R2:     %.6f\n',R2);
fprintf('RMSE:   %.4f cm\n',RMSE);
fprintf('Bias:  %+.4f cm\n',bias);

% Existing expected performance
if abs(R2-0.617)>0.02 || abs(RMSE-7.683)>0.5
    warning(['Validation does not closely reproduce ' ...
        'the existing reported model performance.']);
end

%% 8. Performance by ridge class

fprintf('\n============================================\n');
fprintf('CLASS-SPECIFIC PERFORMANCE\n');
fprintf('============================================\n');

fprintf(['Group             Ridges Obs    ' ...
    'Bias(cm) RMSE(cm) MAE(cm)\n']);

for g = 1:3

    rr = ridgeGroup==g;

    groupIDs = ids(rr);

    ii = ismember(ridge,groupIDs);

    % Equal weight for each ridge WITHIN the group
    wg = zeros(nnz(ii),1);

    groupRidge = ridge(ii);
    groupError = residual(ii);

    for k = 1:numel(groupIDs)

        jj = groupRidge==groupIDs(k);

        wg(jj) = 1/(numel(groupIDs)*nnz(jj));

    end

    groupBias = sum(wg.*groupError);
    groupRMSE = sqrt(sum(wg.*groupError.^2));
    groupMAE = sum(wg.*abs(groupError));

    fprintf('%-16s %5d %5d    %+7.2f  %7.2f  %7.2f\n', ...
        char(groupNames(g)), ...
        nnz(rr),nnz(ii), ...
        groupBias,groupRMSE,groupMAE);

end

%% 9. Ridge-level class summary
%
% This avoids letting ridges with many scans
% dominate the assessment.

fprintf('\n============================================\n');
fprintf('RIDGE-MEAN RESIDUAL DISTRIBUTION\n');
fprintf('============================================\n');

for g = 1:3

    ii = ridgeGroup==g;

    b = ridgeBias(ii);

    fprintf('\n%s (N=%d ridges)\n', ...
        groupNames(g),nnz(ii));

    fprintf('Mean bias:       %+.3f cm\n',mean(b));
    fprintf('Median bias:     %+.3f cm\n',median(b));
    fprintf('Minimum bias:    %+.3f cm\n',min(b));
    fprintf('Maximum bias:    %+.3f cm\n',max(b));

    fprintf('Overpredicted:   %d ridges\n',nnz(b>0));
    fprintf('Underpredicted:  %d ridges\n',nnz(b<0));

end

%% 10. Individual ridges
%
% Print all ridges to identify systematic patterns
% and influential errors.

fprintf('\n============================================\n');
fprintf('INDIVIDUAL RIDGE PERFORMANCE\n');
fprintf('============================================\n');

fprintf(['Ridge Group             N  Hinitial ' ...
    'Observed Predicted   Bias     RMSE\n']);

for k = 1:nR

    fprintf(['R%-4d %-16s %3d  %7.3f ' ...
        '%8.2f %9.2f %+8.2f %8.2f\n'], ...
        ids(k),char(groupNames(ridgeGroup(k))), ...
        ridgeN(k),initialH(k), ...
        ridgeMeanObs(k),ridgeMeanPred(k), ...
        ridgeBias(k),ridgeRMSE(k));

end

%% 11. Diagnostic interpretation

fprintf('\n============================================\n');
fprintf('INTERPRETATION\n');
fprintf('============================================\n');

fprintf(['Residual = predicted - observed.\n' ...
    'Positive = overprediction.\n' ...
    'Negative = underprediction.\n']);

fprintf('\nSmall FYI sample: %d ridges.\n', ...
    nnz(ridgeGroup==1));

fprintf(['Check whether small FYI ridges show ' ...
    'consistent signed bias.\n']);

fprintf(['Do not interpret the small-ridge group ' ...
    'as an independently validated regional sample.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
