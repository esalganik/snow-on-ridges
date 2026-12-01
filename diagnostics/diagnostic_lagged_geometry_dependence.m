
%% DIAGNOSTIC: LAGGED SAIL GEOMETRY
%
% PURPOSE
% Test whether snow accumulation is predictable from
% sail geometry measured at the preceding ALS survey.
%
% COMPARED MODELS
% M0: Season
% M1: Season + current W/H
% M2: Season + previous W/H
% M3: Season + initial W/H
% M4: Season + current W/H + previous W/H
%
% RESPONSE
% Cumulative Snow30_cm since each ridge's reference scan.
%
% IMPORTANT
% All models use IDENTICAL non-reference observations.
% Whole ridges are excluded for cross-validation.
%
% READ ONLY
% No files saved.
% No processed data modified.
% No figures generated.

clear;
clc;

%% 1. Load tracked observations

root = fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile(root, ...
    'processed','ridge_width_corrected.mat');

assert(isfile(inputFile), ...
    'Missing tracked dataset: %s',inputFile);

A = load(inputFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = { ...
    'RidgeID','ScanIndex','DateNum', ...
    'SeasonDay','AgeDays','WH_min', ...
    'W_min_m','H_A35_m','WH_A35', ...
    'Snow30_cm','QCpass','IceType'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Tracked dataset is missing required fields.');

%% 2. Reproduce original QC selection

valid = logical(T.QCpass) & ...
    isfinite(T.RidgeID) & ...
    isfinite(T.ScanIndex) & ...
    isfinite(T.DateNum) & ...
    isfinite(T.SeasonDay) & ...
    isfinite(T.AgeDays) & ...
    isfinite(T.WH_min) & T.WH_min>0 & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.WH_A35) & ...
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

ridgeAll = double(T.RidgeID(:));
ids = unique(ridgeAll);

nR = numel(ids);
nAll = height(T);

assert(nAll==385 && nR==43, ...
    'Expected 385 observations and 43 ridges.');

%% 3. Construct previous and initial geometry
%
% Previous W/H is taken from the preceding QC-valid
% observation of the SAME ridge.
%
% The lag therefore varies between surveys.
% First observations have no lagged predictor.
%
% This is NOT necessarily the immediately preceding
% ALS survey if that survey lacked valid geometry.

WHall = double(T.WH_min(:));
dateAll = double(T.DateNum(:));

WHprevious = nan(nAll,1);
WHinitial = nan(nAll,1);

lagDays = nan(nAll,1);
referenceObs = false(nAll,1);

for k = 1:nR

    ii = find(ridgeAll==ids(k));

    % Chronological ordering is already established.
    first = ii(1);

    referenceObs(first)=true;

    WHinitial(ii)=WHall(first);

    if numel(ii)>1

        currentIdx = ii(2:end);
        previousIdx = ii(1:end-1);

        WHprevious(currentIdx) = WHall(previousIdx);

        lagDays(currentIdx) = ...
            dateAll(currentIdx)-dateAll(previousIdx);

    end

end

assert(nnz(referenceObs)==nR, ...
    'Reference observation count incorrect.');

%% 4. Select identical non-reference observations
%
% Remove reference observations because previous
% geometry is unavailable.
%
% Retain only strictly positive temporal lags.

use = ~referenceObs & ...
    isfinite(WHprevious) & WHprevious>0 & ...
    isfinite(WHinitial) & WHinitial>0 & ...
    isfinite(lagDays) & lagDays>0;

ridge = ridgeAll(use);

idsUsed = unique(ridge);

n = nnz(use);

assert(numel(idsUsed)==nR, ...
    'Some ridges have no usable lagged observations.');

season = double(T.SeasonDay(use))/100;

WHcurrent = WHall(use);
WHprev = WHprevious(use);
WHinit = WHinitial(use);

snow = double(T.Snow30_cm(use));

lag = lagDays(use);

ice = upper(strtrim(string(T.IceType(use))));

assert(all(ice=="FYI" | ice=="SYI"), ...
    'Unexpected ice type.');

fprintf('\n');
fprintf('============================================\n');
fprintf('LAGGED GEOMETRY DEPENDENCE\n');
fprintf('============================================\n');

fprintf('Original observations: %d\n',nAll);
fprintf('Reference observations excluded: %d\n', ...
    nnz(referenceObs));
fprintf('Lagged observations: %d\n',n);
fprintf('Ridges retained: %d\n',numel(idsUsed));

fprintf('\n');
fprintf('PREVIOUS-SURVEY TIME INTERVALS\n');

fprintf('Minimum: %.1f days\n',min(lag));
fprintf('Median: %.1f days\n',median(lag));
fprintf('Mean: %.1f days\n',mean(lag));
fprintf('Maximum: %.1f days\n',max(lag));

fprintf('Intervals <= 14 days: %d\n', ...
    nnz(lag<=14));

fprintf('Intervals > 14 days: %d\n', ...
    nnz(lag>14));

fprintf('Intervals > 30 days: %d\n', ...
    nnz(lag>30));

%% 5. Define models

modelNames = { ...
    'M0 Season only', ...
    'M1 Season + current WH', ...
    'M2 Season + previous WH', ...
    'M3 Season + initial WH', ...
    'M4 Season + current + previous WH'};

X = { ...
    [ones(n,1),season], ...
    [ones(n,1),season,WHcurrent], ...
    [ones(n,1),season,WHprev], ...
    [ones(n,1),season,WHinit], ...
    [ones(n,1),season,WHcurrent,WHprev]};

nModels = numel(X);

%% 6. Ridge-balanced weights

weights = zeros(n,1);

for k = 1:numel(idsUsed)

    q = ridge==idsUsed(k);

    weights(q) = 1/(numel(idsUsed)*nnz(q));

end

meanSnow = sum(weights.*snow);

SST = sum(weights.*(snow-meanSnow).^2);

assert(SST>0,'Zero response variance.');

%% 7. Ridge-balanced LORO cross-validation

cvR2 = nan(nModels,1);
cvRMSE = nan(nModels,1);
cvBias = nan(nModels,1);

predCV = nan(n,nModels);
coef = cell(nModels,1);

for m = 1:nModels

    Xm = X{m};

    % Full-data OLS fit
    coef{m} = Xm\snow;

    % Leave one entire physical ridge out
    for k = 1:numel(idsUsed)

        test = ridge==idsUsed(k);
        train = ~test;

        b = Xm(train,:)\snow(train);

        predCV(test,m) = Xm(test,:)*b;

    end

    assert(all(isfinite(predCV(:,m))), ...
        'Nonfinite LORO predictions.');

    e = predCV(:,m)-snow;

    cvRMSE(m) = sqrt(sum(weights.*e.^2));

    cvR2(m) = 1-sum(weights.*e.^2)/SST;

    cvBias(m) = sum(weights.*e);

end

%% 8. Main validation results

fprintf('\n');
fprintf('============================================\n');
fprintf('RIDGE-BALANCED LORO PERFORMANCE\n');
fprintf('============================================\n');

fprintf('%-38s %9s %10s %10s\n', ...
    'Model','CV R2','RMSE cm','Bias cm');

for m = 1:nModels

    fprintf('%-38s %9.4f %10.3f %+10.3f\n', ...
        modelNames{m}, ...
        cvR2(m),cvRMSE(m),cvBias(m));

end

%% 9. Compare geometry contributions

fprintf('\n');
fprintf('============================================\n');
fprintf('GEOMETRY PREDICTIVE VALUE\n');
fprintf('============================================\n');

fprintf('\nCurrent vs season only:\n');

fprintf('Delta CV R2: %+.4f\n', ...
    cvR2(2)-cvR2(1));

fprintf('Delta RMSE: %+.3f cm\n', ...
    cvRMSE(2)-cvRMSE(1));

fprintf('\nPrevious vs season only:\n');

fprintf('Delta CV R2: %+.4f\n', ...
    cvR2(3)-cvR2(1));

fprintf('Delta RMSE: %+.3f cm\n', ...
    cvRMSE(3)-cvRMSE(1));

fprintf('\nCurrent vs previous geometry:\n');

fprintf('Delta CV R2: %+.4f\n', ...
    cvR2(2)-cvR2(3));

fprintf('Delta RMSE: %+.3f cm\n', ...
    cvRMSE(2)-cvRMSE(3));

fprintf('\nBoth geometry terms vs current alone:\n');

fprintf('Delta CV R2: %+.4f\n', ...
    cvR2(5)-cvR2(2));

fprintf('Delta RMSE: %+.3f cm\n', ...
    cvRMSE(5)-cvRMSE(2));

%% 10. FYI / SYI performance

fprintf('\n');
fprintf('============================================\n');
fprintf('ICE-TYPE-SPECIFIC PERFORMANCE\n');
fprintf('============================================\n');

fprintf(['%-38s %10s %10s ' ...
    '%10s %10s\n'], ...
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

%% 11. Relationship between previous and current WH

fprintf('\n');
fprintf('============================================\n');
fprintf('GEOMETRY RELATIONSHIPS\n');
fprintf('============================================\n');

deltaWH = WHcurrent-WHprev;

fprintf('Mean WH change per survey: %+.3f\n', ...
    mean(deltaWH));

fprintf('Median WH change per survey: %+.3f\n', ...
    median(deltaWH));

fprintf('Positive WH changes: %d\n', ...
    nnz(deltaWH>0));

fprintf('Negative WH changes: %d\n', ...
    nnz(deltaWH<0));

fprintf('Pearson current vs previous WH: %.4f\n', ...
    corr(WHcurrent,WHprev));

fprintf('Pearson snow vs current WH: %.4f\n', ...
    corr(snow,WHcurrent));

fprintf('Pearson snow vs previous WH: %.4f\n', ...
    corr(snow,WHprev));

%% 12. Full-sample coefficients

fprintf('\n');
fprintf('============================================\n');
fprintf('FULL-SAMPLE COEFFICIENTS\n');
fprintf('============================================\n');

for m = 1:nModels

    fprintf('\n%s\n',modelNames{m});

    fprintf('Coefficients: ');
    fprintf('%+.5f ',coef{m});
    fprintf('\n');

end

%% 13. Interpretation warnings

fprintf('\n');
fprintf('============================================\n');
fprintf('IMPORTANT LIMITATIONS\n');
fprintf('============================================\n');

fprintf(['The response remains cumulative accumulation ' ...
    'since each ridge reference scan.\n']);

fprintf(['Previous WH is from the preceding QC-valid ' ...
    'ridge observation, not necessarily every ALS survey.\n']);

fprintf(['Earlier geometry and cumulative snow ' ...
    'may still be temporally correlated.\n']);

fprintf(['A lagged predictor reduces contemporaneous ' ...
    'measurement sharing but does not establish causality.\n']);

fprintf(['CV results use the same non-reference ' ...
    'observations for every model.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
