
%% DIAGNOSTIC: INITIAL VS CURRENT SAIL GEOMETRY
%
% Tests whether current W/H predicts snow accumulation
% better than the original reference-scan W/H.
%
% 43 tracked ridges, 385 observations.
% Ridge-balanced leave-one-ridge-out cross-validation.
%
% NO files saved.
% NO files modified.
% NO figures generated.

clear;
clc;

%% 1. Load observations

root = fileparts(fileparts(mfilename('fullpath')));

file = fullfile(root, ...
    'processed','ridge_width_corrected.mat');

assert(isfile(file),'Missing file: %s',file);

A = load(file,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = {'RidgeID','ScanIndex','DateNum', ...
    'SeasonDay','WH_min','W_min_m', ...
    'WH_A35','H_A35_m','Snow30_cm', ...
    'AgeDays','QCpass','IceType'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Required observation fields missing.');

%% 2. Same QC as original regression

valid = logical(T.QCpass) & ...
    isfinite(T.RidgeID) & ...
    isfinite(T.DateNum) & ...
    isfinite(T.SeasonDay) & ...
    isfinite(T.AgeDays) & ...
    isfinite(T.WH_min) & T.WH_min>0 & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & ...
    isfinite(T.WH_A35) & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.Snow30_cm);

T = T(valid,:);

ids0 = unique(T.RidgeID);
keep = false(height(T),1);

for k = 1:numel(ids0)
    q = T.RidgeID==ids0(k);
    if nnz(q)>=2
        keep(q)=true;
    end
end

T = sortrows(T(keep,:), ...
    {'RidgeID','DateNum','ScanIndex'});

ridge = double(T.RidgeID(:));
ids = unique(ridge);

nR = numel(ids);
n = height(T);

assert(n==385 && nR==43, ...
    'Expected 385 observations from 43 ridges.');

%% 3. Current and initial geometry

season = double(T.SeasonDay(:))/100;

WHcurrent = double(T.WH_min(:));

snow = double(T.Snow30_cm(:));

ice = upper(strtrim(string(T.IceType(:))));

assert(all(ice=="FYI" | ice=="SYI"), ...
    'Unexpected ice type.');

WHinitial = nan(n,1);
referenceDate = nan(nR,1);

for k = 1:nR

    q = find(ridge==ids(k));

    % First available QC-valid observation.
    first = q(1);

    WHinitial(q) = WHcurrent(first);

    referenceDate(k) = double(T.DateNum(first));

end

deltaWH = WHcurrent-WHinitial;

assert(all(isfinite(WHinitial) & WHinitial>0), ...
    'Invalid initial W/H.');

%% 4. Define regression models

modelNames = { ...
    'M0 Season only', ...
    'M1 Season + current WH', ...
    'M2 Season + initial WH', ...
    'M3 Season + initial + current WH', ...
    'M4 Season + initial + delta WH'};

X = { ...
    [ones(n,1),season], ...
    [ones(n,1),season,WHcurrent], ...
    [ones(n,1),season,WHinitial], ...
    [ones(n,1),season,WHinitial,WHcurrent], ...
    [ones(n,1),season,WHinitial,deltaWH]};

nModels = numel(X);

%% 5. Ridge-balanced weights

weights = zeros(n,1);

for k = 1:nR

    q = ridge==ids(k);

    weights(q) = 1/(nR*nnz(q));

end

ymean = sum(weights.*snow);

SST = sum(weights.*(snow-ymean).^2);

%% 6. Fit and validate all models

cvR2 = nan(nModels,1);
cvRMSE = nan(nModels,1);
cvBias = nan(nModels,1);

predCV = nan(n,nModels);
coeff = cell(nModels,1);

for m = 1:nModels

    Xm = X{m};

    coeff{m} = Xm\snow;

    for k = 1:nR

        test = ridge==ids(k);
        train = ~test;

        b = Xm(train,:)\snow(train);

        predCV(test,m) = Xm(test,:)*b;

    end

    e = predCV(:,m)-snow;

    cvRMSE(m) = sqrt(sum(weights.*e.^2));

    cvR2(m) = 1-sum(weights.*e.^2)/SST;

    cvBias(m) = sum(weights.*e);

end

%% 7. Baseline checks

bExpected = [-15.587402;7.757585;2.755804];

assert(max(abs(coeff{2}-bExpected))<0.01, ...
    'Original regression coefficients not reproduced.');

assert(abs(cvR2(2)-0.616973)<0.01, ...
    'Original CV R2 not reproduced.');

assert(abs(cvRMSE(2)-7.6829)<0.2, ...
    'Original CV RMSE not reproduced.');

% M3 and M4 should be mathematically equivalent.

equivalenceError = ...
    max(abs(predCV(:,4)-predCV(:,5)));

assert(equivalenceError<1e-8, ...
    'Initial/current and initial/change models differ.');

%% 8. Main performance comparison

fprintf('\n');
fprintf('============================================\n');
fprintf('INITIAL VS CURRENT GEOMETRY\n');
fprintf('============================================\n');

fprintf('Observations: %d\n',n);
fprintf('Ridges: %d\n',nR);

fprintf('\nRIDGE-BALANCED LORO PERFORMANCE\n');

fprintf('%-38s %9s %10s %10s\n', ...
    'Model','CV R2','RMSE cm','Bias cm');

for m = 1:nModels

    fprintf('%-38s %9.4f %10.3f %+10.3f\n', ...
        modelNames{m}, ...
        cvR2(m),cvRMSE(m),cvBias(m));

end

%% 9. Geometry changes

fprintf('\n');
fprintf('============================================\n');
fprintf('GEOMETRY EVOLUTION\n');
fprintf('============================================\n');

fprintf('Initial WH range: %.3f to %.3f\n', ...
    min(WHinitial),max(WHinitial));

fprintf('Current WH range: %.3f to %.3f\n', ...
    min(WHcurrent),max(WHcurrent));

fprintf('Mean delta WH: %+.3f\n',mean(deltaWH));
fprintf('Median delta WH: %+.3f\n',median(deltaWH));

fprintf('Increasing WH observations: %d\n', ...
    nnz(deltaWH>0));

fprintf('Decreasing WH observations: %d\n', ...
    nnz(deltaWH<0));

fprintf('Unchanged WH observations: %d\n', ...
    nnz(abs(deltaWH)<1e-10));

%% 10. Compare predictor performance within ice types

fprintf('\n');
fprintf('============================================\n');
fprintf('ICE-TYPE-SPECIFIC PERFORMANCE\n');
fprintf('============================================\n');

fprintf(['%-38s %10s %10s %10s %10s\n'], ...
    'Model','FYI bias','SYI bias', ...
    'FYI RMSE','SYI RMSE');

for m = 1:nModels

    e = predCV(:,m)-snow;

    groupBias = nan(2,1);
    groupRMSE = nan(2,1);

    for g = 1:2

        if g==1
            q = ice=="FYI";
        else
            q = ice=="SYI";
        end

        wg = weights(q);
        wg = wg/sum(wg);

        eg = e(q);

        groupBias(g) = sum(wg.*eg);
        groupRMSE(g) = sqrt(sum(wg.*eg.^2));

    end

    fprintf('%-38s %+10.2f %+10.2f %10.2f %10.2f\n', ...
        modelNames{m}, ...
        groupBias(1),groupBias(2), ...
        groupRMSE(1),groupRMSE(2));

end

%% 11. Geometry-only contribution

fprintf('\n');
fprintf('============================================\n');
fprintf('PREDICTIVE VALUE OF GEOMETRY\n');
fprintf('============================================\n');

fprintf('Current WH vs season only:\n');

fprintf('  Delta CV R2:   %+.4f\n', ...
    cvR2(2)-cvR2(1));

fprintf('  Delta RMSE:    %+.3f cm\n', ...
    cvRMSE(2)-cvRMSE(1));

fprintf('\nInitial WH vs season only:\n');

fprintf('  Delta CV R2:   %+.4f\n', ...
    cvR2(3)-cvR2(1));

fprintf('  Delta RMSE:    %+.3f cm\n', ...
    cvRMSE(3)-cvRMSE(1));

fprintf('\nCurrent vs initial geometry:\n');

fprintf('  Delta CV R2:   %+.4f\n', ...
    cvR2(2)-cvR2(3));

fprintf('  Delta RMSE:    %+.3f cm\n', ...
    cvRMSE(2)-cvRMSE(3));

fprintf('\nBoth geometry terms vs current alone:\n');

fprintf('  Delta CV R2:   %+.4f\n', ...
    cvR2(4)-cvR2(2));

fprintf('  Delta RMSE:    %+.3f cm\n', ...
    cvRMSE(4)-cvRMSE(2));

%% 12. Coefficients

fprintf('\n');
fprintf('============================================\n');
fprintf('FULL-SAMPLE COEFFICIENTS\n');
fprintf('============================================\n');

for m = 1:nModels

    fprintf('\n%s\n',modelNames{m});

    fprintf('Coefficients: ');
    fprintf('%+.5f ',coeff{m});
    fprintf('\n');

end

fprintf('\nM3 / M4 prediction difference: %.3e cm\n', ...
    equivalenceError);

fprintf('\n');
fprintf('============================================\n');
fprintf('IMPORTANT LIMITATION\n');
fprintf('============================================\n');

fprintf(['Initial WH is constant within each ridge; ' ...
    'current WH evolves with snow accumulation.\n']);

fprintf(['A predictive advantage for current WH does not ' ...
    'establish causal independence from the ALS response.\n']);

fprintf(['The test does not isolate shared measurement errors ' ...
    'or geometric changes caused by snow.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
