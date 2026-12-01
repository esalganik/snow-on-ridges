
% =========================================================
% A11 - REPRODUCE TRACKED-RIDGE SNOW MODEL
%
% Reproduces the original A41/Fig4 statistical analysis.
%
% INPUT:
%   processed/ridge_width_corrected.mat
%
% OUTPUT:
%   processed/snow_model_results.mat
%
% MODELS:
%   M1: Seasonal date
%   M2: Current corrected W/H
%   M3: Seasonal date + corrected W/H
%
% REFERENCE MODELS:
%   Original A35 W/H
%   Seasonal date + original A35 W/H
%
% METHODS:
%   - Original A41 observation selection
%   - Ordinary least-squares regression
%   - Leave-one-ridge-out cross-validation
%   - Ridge-balanced CV R2 and RMSE
%   - Ridge-balanced date and age summaries
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','ridge_width_corrected.mat');

outputFile = fullfile( ...
    projectDir,'processed','snow_model_results.mat');

assert(isfile(inputFile), ...
    'A10 output missing: %s',inputFile);

% =========================================================
% ORIGINAL A41 SETTINGS
% =========================================================

seasonStart = datetime(2019,10,1);

ageEdges = 0:20:240;
ageCenters = ageEdges(1:end-1)+10;

minRidges = 3;

minObservationsPerRidge = 2;

% Time predictor is in units of 100 days.
seasonScale = 100;

% =========================================================
% LOAD A10 DATASET
% =========================================================

S = load(inputFile,'CorrectedObservations');

assert(isfield(S,'CorrectedObservations'), ...
    'CorrectedObservations missing.');

T = S.CorrectedObservations;

required = { ...
    'RidgeID', ...
    'ScanIndex', ...
    'DateNum', ...
    'AgeDays', ...
    'SeasonDay', ...
    'W_A35_m', ...
    'H_A35_m', ...
    'WH_A35', ...
    'Snow30_cm', ...
    'W_min_m', ...
    'WH_min', ...
    'QCpass'};

assert(all(ismember( ...
    required,T.Properties.VariableNames)), ...
    'A10 table is missing required variables.');

nAll = height(T);

assert(nAll>0,'A10 table is empty.');

% =========================================================
% ORIGINAL A41 CORRECTION QC
% =========================================================

valid = ...
    T.QCpass & ...
    isfinite(T.W_min_m) & ...
    T.W_min_m>0 & ...
    isfinite(T.WH_min) & ...
    T.WH_min>0 & ...
    isfinite(T.WH_A35) & ...
    isfinite(T.H_A35_m) & ...
    T.H_A35_m>0 & ...
    isfinite(T.Snow30_cm) & ...
    isfinite(T.SeasonDay) & ...
    isfinite(T.AgeDays) & ...
    isfinite(T.DateNum);

if any(~valid)

    fprintf('\nCORRECTION QC EXCLUSIONS\n');

    failed = T(~valid,:);

    for j = 1:height(failed)

        fprintf('R%d scan %d\n', ...
            failed.RidgeID(j), ...
            failed.ScanIndex(j));

    end

end

nFailedQC = nnz(~valid);

T = T(valid,:);

% =========================================================
% MINIMUM TWO OBSERVATIONS PER RIDGE
% =========================================================

ids0 = unique(T.RidgeID);

keep = false(height(T),1);

for i = 1:numel(ids0)

    ii = T.RidgeID==ids0(i);

    if nnz(ii)>=minObservationsPerRidge

        keep(ii) = true;

    end

end

nRemovedFewObs = nnz(~keep);

T = T(keep,:);

T = sortrows(T,{'RidgeID','ScanIndex'});

% =========================================================
% EXTRACT MODEL VARIABLES
% =========================================================

ridge = double(T.RidgeID(:));

date_num = double(T.DateNum(:));

age = double(T.AgeDays(:));

season_day = double(T.SeasonDay(:));

W = double(T.W_min_m(:));

H = double(T.H_A35_m(:));

WH = double(T.WH_min(:));

WH_old = double(T.WH_A35(:));

snow = double(T.Snow30_cm(:));

ids = unique(ridge);

nR = numel(ids);
n = numel(snow);

assert(n>=3 && nR>=3, ...
    'Insufficient observations for model fitting.');

% =========================================================
% VERIFY CORRECTED W/H CONSISTENCY
% =========================================================

expectedWH = W./H;

differenceWH = abs(WH-expectedWH);

assert(all( ...
    differenceWH<=1e-8.*max(1,abs(WH))), ...
    'A10 corrected W/H is internally inconsistent.');

% =========================================================
% PRINT DATASET SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('A11 - TRACKED-RIDGE SNOW MODEL\n');
fprintf('====================================================\n');

fprintf('A10 observations: %d\n',nAll);

fprintf('Correction QC excluded: %d\n',nFailedQC);

fprintf('Minimum-observation exclusions: %d\n', ...
    nRemovedFewObs);

fprintf('Final observations: %d\n',n);

fprintf('Final ridges: %d\n',nR);

fprintf('\nMean original A35 W/H: %.4f\n', ...
    mean(WH_old));

fprintf('Mean corrected W/H:    %.4f\n', ...
    mean(WH));

fprintf('Mean original width:   %.4f m\n', ...
    mean(T.W_A35_m));

fprintf('Mean corrected width:  %.4f m\n', ...
    mean(W));

% =========================================================
% RIDGE-BALANCED WEIGHTS
%
% Each physical ridge contributes equal total weight,
% regardless of the number of observed dates.
%
% The regression fits within each LORO fold remain
% UNWEIGHTED, exactly as in original A41.
% =========================================================

weights = zeros(n,1);

for i = 1:nR

    ii = ridge==ids(i);

    weights(ii) = 1/nnz(ii);

end

weights = weights/sum(weights);

assert(abs(sum(weights)-1)<1e-12, ...
    'Ridge-balanced weights do not sum to one.');

% =========================================================
% RIDGE-BALANCED TOTAL VARIANCE
% =========================================================

weightedMeanSnow = sum(weights.*snow);

SST = sum( ...
    weights.*(snow-weightedMeanSnow).^2);

assert(isfinite(SST) && SST>0, ...
    'Snow response has no usable variance.');

% =========================================================
% MAIN MODEL MATRICES
% =========================================================

t = season_day/seasonScale;

X = { ...
    t, ...
    WH, ...
    [t WH]};

modelNames = { ...
    'Seasonal date', ...
    'Corrected current W/H', ...
    'Seasonal date + corrected W/H'};

nModels = numel(X);

% =========================================================
% LEAVE-ONE-RIDGE-OUT CROSS-VALIDATION
% =========================================================

pred = nan(n,nModels);

CVR2 = nan(nModels,1);

RMSE = nan(nModels,1);

fprintf('\n====================================================\n');
fprintf('RIDGE-BALANCED LORO VALIDATION\n');
fprintf('====================================================\n');

for m = 1:nModels

    Xm = X{m};

    for i = 1:nR

        test = ridge==ids(i);

        train = ~test;

        assert(nnz(train)>size(Xm,2)+1, ...
            'Insufficient training observations.');

        % Original A41:
        % ordinary unweighted fitlm within each fold.

        mdl = fitlm( ...
            Xm(train,:), ...
            snow(train));

        pred(test,m) = predict( ...
            mdl,Xm(test,:));

    end

    assert(all(isfinite(pred(:,m))), ...
        'Nonfinite cross-validation predictions.');

    err = snow-pred(:,m);

    CVR2(m) = ...
        1-sum(weights.*err.^2)/SST;

    RMSE(m) = ...
        sqrt(sum(weights.*err.^2));

    fprintf('\n%s\n',modelNames{m});

    fprintf('CV R2: %.6f\n',CVR2(m));

    fprintf('RMSE:  %.6f cm\n',RMSE(m));

end

% Model M3 predictions used for Figure 3/4.
snow_pred = pred(:,3);

% =========================================================
% REFERENCE MODELS USING ORIGINAL A35 W/H
%
% Same observations and LORO splits.
% =========================================================

Xold = { ...
    WH_old, ...
    [t WH_old]};

oldNames = { ...
    'Original A35 W/H', ...
    'Seasonal date + original A35 W/H'};

CVR2_old = nan(2,1);

RMSE_old = nan(2,1);

pred_old = nan(n,2);

for m = 1:2

    Xm = Xold{m};

    for i = 1:nR

        test = ridge==ids(i);

        train = ~test;

        mdl = fitlm( ...
            Xm(train,:),snow(train));

        pred_old(test,m) = predict( ...
            mdl,Xm(test,:));

    end

    assert(all(isfinite(pred_old(:,m))), ...
        'Nonfinite original-width predictions.');

    err = snow-pred_old(:,m);

    CVR2_old(m) = ...
        1-sum(weights.*err.^2)/SST;

    RMSE_old(m) = ...
        sqrt(sum(weights.*err.^2));

end

fprintf('\n====================================================\n');
fprintf('ORIGINAL VS CORRECTED WIDTH MODELS\n');
fprintf('====================================================\n');

for m = 1:2

    fprintf('\n%s\n',oldNames{m});

    fprintf('CV R2: %.6f\n',CVR2_old(m));

    fprintf('RMSE:  %.6f cm\n',RMSE_old(m));

end

deltaCVR2 = CVR2(3)-CVR2_old(2);

deltaRMSE = RMSE(3)-RMSE_old(2);

fprintf('\nCorrected minus original:\n');

fprintf('Delta CV R2: %+.6f\n',deltaCVR2);

fprintf('Delta RMSE:  %+.6f cm\n',deltaRMSE);

% =========================================================
% FULL-DATA ORDINARY LEAST-SQUARES MODELS
%
% Original A41 fits unweighted OLS.
% Do not use ridge-balanced weights for this fit.
% =========================================================

fullModels = cell(nModels,1);

Coefficients = cell(nModels,1);

FullR2 = nan(nModels,1);

FullRMSE = nan(nModels,1);

for m = 1:nModels

    mdl = fitlm(X{m},snow);

    fullModels{m} = mdl;

    Coefficients{m} = ...
        mdl.Coefficients.Estimate;

    FullR2(m) = ...
        mdl.Rsquared.Ordinary;

    fitted = predict(mdl,X{m});

    FullRMSE(m) = sqrt( ...
        mean((snow-fitted).^2));

end

% =========================================================
% ORIGINAL A41 FULL CORRECTED MODEL
%
% Snow (cm) = b0 + b1*t + b2*(W/H)
%
% t = days since 1 Oct 2019 / 100
% =========================================================

b = Coefficients{3};

assert(numel(b)==3, ...
    'Expected three coefficients for M3.');

fprintf('\n====================================================\n');
fprintf('FULL-DATA CORRECTED MODEL\n');
fprintf('====================================================\n');

fprintf( ...
    'Snow (cm) = %.6f %+.6f*t %+.6f*(W/H)\n', ...
    b(1),b(2),b(3));

fprintf( ...
    't = days since 01 Oct 2019 / 100\n');

fprintf('Full-data R2: %.6f\n',FullR2(3));

fprintf('LORO CV R2:   %.6f\n',CVR2(3));

fprintf('LORO RMSE:    %.6f cm\n',RMSE(3));

% =========================================================
% FULL ORIGINAL-WIDTH MODEL
%
% For a direct coefficient comparison.
% =========================================================

originalFullModel = fitlm( ...
    [t WH_old],snow);

originalCoefficients = ...
    originalFullModel.Coefficients.Estimate;

originalFullR2 = ...
    originalFullModel.Rsquared.Ordinary;

fprintf('\nFULL ORIGINAL A35 W/H MODEL\n');

fprintf( ...
    'Snow (cm) = %.6f %+.6f*t %+.6f*(W/H)\n', ...
    originalCoefficients(1), ...
    originalCoefficients(2), ...
    originalCoefficients(3));

fprintf('Full-data R2: %.6f\n',originalFullR2);

% =========================================================
% RIDGE-BALANCED DATE SUMMARIES
%
% Exactly the original A41 aggregation:
% first average repeated observations of each ridge
% within a date, then average across ridges.
% =========================================================

dates = unique(date_num);

nd = numel(dates);

mean_date = nan(nd,1);
pred_date = nan(nd,1);
N_date = zeros(nd,1);

for j = 1:nd

    qdate = date_num==dates(j);

    members = unique(ridge(qdate));

    N_date(j) = numel(members);

    if N_date(j)<minRidges
        continue
    end

    observedPerRidge = ...
        nan(N_date(j),1);

    predictedPerRidge = ...
        nan(N_date(j),1);

    for i = 1:N_date(j)

        ii = qdate & ...
            ridge==members(i);

        observedPerRidge(i) = ...
            mean(snow(ii));

        predictedPerRidge(i) = ...
            mean(snow_pred(ii));

    end

    mean_date(j) = ...
        mean(observedPerRidge);

    pred_date(j) = ...
        mean(predictedPerRidge);

end

% =========================================================
% RIDGE-BALANCED AGE SUMMARIES
% =========================================================

nb = numel(ageCenters);

mean_age = nan(nb,1);
pred_age = nan(nb,1);
N_age = zeros(nb,1);

for j = 1:nb

    qage = ...
        age>=ageEdges(j) & ...
        age<ageEdges(j+1);

    members = unique(ridge(qage));

    N_age(j) = numel(members);

    if N_age(j)<minRidges
        continue
    end

    observedPerRidge = ...
        nan(N_age(j),1);

    predictedPerRidge = ...
        nan(N_age(j),1);

    for i = 1:N_age(j)

        ii = qage & ...
            ridge==members(i);

        observedPerRidge(i) = ...
            mean(snow(ii));

        predictedPerRidge(i) = ...
            mean(snow_pred(ii));

    end

    mean_age(j) = ...
        mean(observedPerRidge);

    pred_age(j) = ...
        mean(predictedPerRidge);

end

% =========================================================
% INDIVIDUAL RIDGE WIDENING
%
% Reproduces the summary in original A41.
% =========================================================

dW = nan(nR,1);

dW_pct = nan(nR,1);

duration = nan(nR,1);

ice = strings(nR,1);

for i = 1:nR

    idx = find(ridge==ids(i));

    [~,ord] = sort(date_num(idx));

    idx = idx(ord);

    first = idx(1);
    last = idx(end);

    dW(i) = W(last)-W(first);

    dW_pct(i) = ...
        100*dW(i)/W(first);

    duration(i) = ...
        date_num(last)-date_num(first);

    ice(i) = string(T.IceType(first));

end

RidgeEvolution = table( ...
    ids,dW,dW_pct,duration,ice, ...
    'VariableNames',{ ...
    'RidgeID', ...
    'WidthChange_m', ...
    'WidthChange_pct', ...
    'ObservationSpan_days', ...
    'IceType'});

fprintf('\n====================================================\n');
fprintf('TRACKED RIDGE WIDENING\n');
fprintf('====================================================\n');

for typ = ["FYI","SYI"]

    ii = ice==typ;

    if ~any(ii)
        continue
    end

    fprintf('\n%s: %d ridges\n',typ,nnz(ii));

    fprintf('Mean widening:   %+.4f m\n', ...
        mean(dW(ii)));

    fprintf('Median widening: %+.4f m\n', ...
        median(dW(ii)));

    fprintf('Mean change:     %+.2f %%\n', ...
        mean(dW_pct(ii)));

    fprintf('Widened:         %d/%d\n', ...
        nnz(dW(ii)>0),nnz(ii));

end

fprintf('\nAll ridges:\n');

fprintf('Mean widening:   %+.4f m\n', ...
    mean(dW));

fprintf('Median widening: %+.4f m\n', ...
    median(dW));

% =========================================================
% PREDICTIONS FOR EVERY RIDGE-DATE
%
% These are the predictions that Figure 3/4 should
% use. No model fitting is needed during plotting.
% =========================================================

Predictions = T;

Predictions.Pred_Time_cm = pred(:,1);

Predictions.Pred_WH_cm = pred(:,2);

Predictions.Pred_TimeWH_cm = pred(:,3);

Predictions.Pred_OriginalWH_cm = ...
    pred_old(:,1);

Predictions.Pred_OriginalTimeWH_cm = ...
    pred_old(:,2);

Predictions.RidgeBalancedWeight = weights;

Predictions.Residual_TimeWH_cm = ...
    snow-pred(:,3);

% =========================================================
% SUMMARY TABLES FOR FIGURE REPRODUCTION
% =========================================================

DateSummary = table( ...
    datetime(dates,'ConvertFrom','datenum'), ...
    N_date, ...
    mean_date, ...
    pred_date, ...
    'VariableNames',{ ...
    'Date', ...
    'Nridges', ...
    'ObservedSnow_cm', ...
    'PredictedSnow_cm'});

AgeSummary = table( ...
    ageCenters(:), ...
    N_age, ...
    mean_age, ...
    pred_age, ...
    'VariableNames',{ ...
    'AgeDays', ...
    'Nridges', ...
    'ObservedSnow_cm', ...
    'PredictedSnow_cm'});

% =========================================================
% MODEL STATISTICS
% =========================================================

ModelStatistics = table( ...
    string(modelNames(:)), ...
    CVR2, ...
    RMSE, ...
    FullR2, ...
    FullRMSE, ...
    'VariableNames',{ ...
    'Model', ...
    'CV_R2', ...
    'CV_RMSE_cm', ...
    'Full_R2', ...
    'Full_RMSE_cm'});

OriginalModelStatistics = table( ...
    string(oldNames(:)), ...
    CVR2_old, ...
    RMSE_old, ...
    'VariableNames',{ ...
    'Model', ...
    'CV_R2', ...
    'CV_RMSE_cm'});

% =========================================================
% COMPACT MODEL RESULTS
% =========================================================

ModelResults = struct();

ModelResults.ModelNames = modelNames;

ModelResults.Coefficients = Coefficients;

ModelResults.FullR2 = FullR2;

ModelResults.CVR2 = CVR2;

ModelResults.RMSE_cm = RMSE;

ModelResults.CorrectedCoefficients = b;

ModelResults.OriginalCoefficients = ...
    originalCoefficients;

ModelResults.OriginalFullR2 = ...
    originalFullR2;

ModelResults.OriginalCVR2 = ...
    CVR2_old;

ModelResults.OriginalRMSE_cm = ...
    RMSE_old;

ModelResults.DeltaCVR2 = deltaCVR2;

ModelResults.DeltaRMSE_cm = deltaRMSE;

ModelResults.WeightedMeanSnow_cm = ...
    weightedMeanSnow;

ModelResults.WeightedSST = SST;

ModelResults.Nridges = nR;

ModelResults.Nobservations = n;

% =========================================================
% SETTINGS / REPRODUCIBILITY METADATA
% =========================================================

Settings = struct();

Settings.seasonStart = seasonStart;

Settings.seasonScale_days = seasonScale;

Settings.ageEdges_days = ageEdges;

Settings.ageCenters_days = ageCenters;

Settings.minRidgesPerBin = minRidges;

Settings.minObservationsPerRidge = ...
    minObservationsPerRidge;

Settings.crossValidation = ...
    'Leave-one-ridge-out';

Settings.regression = ...
    'Unweighted ordinary least squares';

Settings.validationScoring = ...
    'Ridge-balanced weighted R2 and RMSE';

Settings.input = ...
    'processed/ridge_width_corrected.mat';

Settings.originalMethod = ...
    'A41 Fig4 snow accumulation model';

% =========================================================
% CONSISTENCY CHECKS
% =========================================================

assert(height(Predictions)==n, ...
    'Prediction table has incorrect row count.');

assert(height(RidgeEvolution)==nR, ...
    'Ridge evolution table has incorrect row count.');

assert(all(isfinite( ...
    Predictions.Pred_TimeWH_cm)), ...
    'Nonfinite model predictions.');

assert(all(isfinite(CVR2)) && ...
       all(isfinite(RMSE)), ...
    'Nonfinite cross-validation statistics.');

assert(all(isfinite(b)), ...
    'Nonfinite regression coefficients.');

% =========================================================
% SAVE REPRODUCIBLE MODEL RESULTS
% =========================================================

outputDir = fileparts(outputFile);

if ~isfolder(outputDir)

    mkdir(outputDir);

end

save(outputFile, ...
    'Predictions', ...
    'ModelStatistics', ...
    'OriginalModelStatistics', ...
    'ModelResults', ...
    'DateSummary', ...
    'AgeSummary', ...
    'RidgeEvolution', ...
    'Settings', ...
    '-v7.3');

% =========================================================
% FINAL SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('A11 - FINAL REPRODUCIBILITY SUMMARY\n');
fprintf('====================================================\n');

fprintf('Ridges:       %d\n',nR);

fprintf('Observations: %d\n',n);

fprintf('\n%-39s %10s %12s\n', ...
    'Model','CV R2','RMSE (cm)');

fprintf('------------------------------------------------------------\n');

for m = 1:nModels

    fprintf('%-39s %10.4f %12.3f\n', ...
        modelNames{m}, ...
        CVR2(m), ...
        RMSE(m));

end

fprintf('%-39s %10.4f %12.3f\n', ...
    'Season + original A35 W/H', ...
    CVR2_old(2), ...
    RMSE_old(2));

fprintf('\nFull model:\n');

fprintf( ...
    'Snow = %.4f %+.4f*t %+.4f*(W/H)\n', ...
    b(1),b(2),b(3));

fprintf('\nSaved:\n%s\n',outputFile);

fprintf('\nOriginal project unchanged.\n');

fprintf('No figures generated.\n');

toc
