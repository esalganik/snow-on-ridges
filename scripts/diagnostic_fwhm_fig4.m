% =========================================================
% FWHM SNOW MODEL FOR THE UMD-RDA UPSCALING (FIGURE 8)
%
% Run after diagnostic_fwhm_orientation_correction.m.
%
% INPUT:
%   processed/ridge_width_fwhm_corrected.mat
%
% MODEL OUTPUT (separate from A11):
%   processed/snow_model_fwhm_results.mat
%
% FIGURE OUTPUT (only if saveFigure = true):
%   figures/Fig4_43_ridges_FWHM.png
%
% Same dataset filters, unweighted fitlm, ridge-balanced LORO
% validation, ridge-balanced summaries and three-panel figure
% formatting as A11 + A12. Only the W/H predictor changes:
% corrected half-height width / A35 sail height.
%
% This calibration is independent of the primary fixed-threshold model.
% =========================================================

clear;
tic

% FIGURE EXPORT SWITCH (default: do not save)
saveFigure = false;
makeFigure = false; % Set true to display the optional alternative figure.

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','ridge_width_fwhm_corrected.mat');

outputFile = fullfile( ...
    projectDir,'processed','snow_model_fwhm_results.mat');

assert(isfile(inputFile), ...
    'FWHM diagnostic output missing: %s',inputFile);

% =========================================================
% MODEL SETTINGS
% =========================================================

seasonStart = datetime(2019,10,1);

ageEdges = 0:20:240;
ageCenters = ageEdges(1:end-1)+10;

minRidges = 3;

minObservationsPerRidge = 2;

% Time predictor is in units of 100 days.
seasonScale = 100;

% =========================================================
% LOAD CORRECTED FWHM DATASET
% =========================================================

S = load(inputFile,'FWHMObservations');

assert(isfield(S,'FWHMObservations'), ...
    'FWHMObservations missing.');

T = S.FWHMObservations;

% A11-compatible aliases; ALL widths here are FWHM-derived.
% These preserve the exact A11 fitting and A12 plotting code.
T.W_min_m = T.W_min_FWHM_m;
T.WH_min = T.WH_min_FWHM;
T.W_A35_m = T.W_axis_FWHM_m;
T.WH_A35 = T.WH_axis_FWHM;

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
    'FWHM table is missing required variables.');

nAll = height(T);

assert(nAll>0,'FWHM table is empty.');

% =========================================================
% OBSERVATION SELECTION USING FWHM CORRECTION QC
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
    'FWHM corrected W/H is internally inconsistent.');

% =========================================================
% PRINT DATASET SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('FWHM - TRACKED-RIDGE SNOW MODEL\n');
fprintf('====================================================\n');

fprintf('FWHM observations: %d\n',nAll);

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
% UNWEIGHTED.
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

        % Fit ordinary unweighted OLS within each fold.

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
% REFERENCE MODELS USING ORIGINAL-AXIS FWHM W/H
%
% Same observations and LORO splits.
% =========================================================

Xold = { ...
    WH_old, ...
    [t WH_old]};

oldNames = { ...
    'Original-axis FWHM W/H', ...
    'Seasonal date + original-axis FWHM W/H'};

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
% Fit unweighted OLS.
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
% FULL CORRECTED MODEL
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
% Ridge-balanced aggregation:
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
    'processed/ridge_width_fwhm_corrected.mat';

Settings.widthDefinition = 'half-height, orientation-corrected';

Settings.originalMethod = ...
    'A41 Fig4 method with corrected FWHM W/H';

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
fprintf('FWHM - FINAL MODEL SUMMARY\n');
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
    'Season + original-axis FWHM W/H', ...
    CVR2_old(2), ...
    RMSE_old(2));

fprintf('\nFull model:\n');

fprintf( ...
    'Snow = %.4f %+.4f*t %+.4f*(W/H)\n', ...
    b(1),b(2),b(3));

fprintf('\nSaved:\n%s\n',outputFile);


toc

% Model output is complete. Avoid generating an unused diagnostic plot.
if ~makeFigure && ~saveFigure
    return
end


% =========================================================
% FIGURE - IDENTICAL LAYOUT AND STYLE TO A12
% =========================================================

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','snow_model_fwhm_results.mat');

figureDir = fullfile(projectDir,'figures');

outputFile = fullfile( ...
    figureDir,'Fig4_43_ridges_FWHM.png');

assert(isfile(inputFile), ...
    'FWHM model results missing: %s',inputFile);

if saveFigure && ~isfolder(figureDir)
    mkdir(figureDir);
end

% =========================================================
% ORIGINAL FIGURE SETTINGS
% =========================================================

dateStart = datetime(2019,9,1);
dateEnd = datetime(2020,5,15);

observedColor = [0.05 0.05 0.05];
predictedColor = [0.20 0.50 0.75];

% Load the original Managua colormap when available
% within the reproducibility project.
% Otherwise use a documented built-in fallback.

cmapFile = fullfile( ...
    projectDir,'inputs','managua.mat');

if isfile(cmapFile)

    C = load(cmapFile);

    if isfield(C,'managua100')
        cmap = C.managua100;
    elseif isfield(C,'managua')
        cmap = C.managua;
    else
        error('Managua colormap variable missing.');
    end

else

    warning(['Managua colormap missing from inputs. ' ...
        'Using parula; colors will differ from original.']);

    cmap = parula(100);

end

assert(size(cmap,2)==3, ...
    'Colormap must be an N x 3 matrix.');

% =========================================================
% LOAD REPRODUCED MODEL RESULTS
% =========================================================

S = load(inputFile, ...
    'Predictions', ...
    'ModelStatistics', ...
    'ModelResults', ...
    'DateSummary', ...
    'AgeSummary');

required = { ...
    'Predictions', ...
    'ModelStatistics', ...
    'ModelResults', ...
    'DateSummary', ...
    'AgeSummary'};

assert(all(isfield(S,required)), ...
    'FWHM model output is incomplete.');

T = S.Predictions;
D = S.DateSummary;
A = S.AgeSummary;
M = S.ModelResults;

% =========================================================
% EXTRACT OBSERVATIONS
% =========================================================

dateNum = double(T.DateNum(:));

age = double(T.AgeDays(:));

snow = double(T.Snow30_cm(:));

W = double(T.W_min_m(:));

H = double(T.H_A35_m(:));

WH = double(T.WH_min(:));

ridge = double(T.RidgeID(:));

% LORO predictions calculated in the model section above.

snowPred = double(T.Pred_TimeWH_cm(:));

assert(all(isfinite( ...
    [dateNum age snow W H WH snowPred]),'all'), ...
    'Nonfinite observations or model predictions.');

nR = numel(unique(ridge));
n = height(T);

assert(n==M.Nobservations && nR==M.Nridges, ...
    'FWHM dataset and model summary disagree.');

% =========================================================
% REPRODUCED RIDGE-BALANCED SUMMARIES
% =========================================================

dates = datenum(D.Date);

meanDate = D.ObservedSnow_cm(:);

predDate = D.PredictedSnow_cm(:);

ageCenters = A.AgeDays(:);

meanAge = A.ObservedSnow_cm(:);

predAge = A.PredictedSnow_cm(:);

CVR2 = M.CVR2(:);

assert(numel(CVR2)>=3, ...
    'FWHM model must contain three CV R2 values.');

% =========================================================
% COLOR LIMITS
% =========================================================

WHlimits = prctile(WH,[2 98]);

snowColorLimits = prctile(snow,[2 98]);

% =========================================================
% FIGURE
% =========================================================

fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[0.5 3 12.5 4]);

ax1 = axes('Parent',fig);
ax2 = axes('Parent',fig);
ax3 = axes('Parent',fig);

annotation(fig,'textbox', ...
    [0.25 0.947 0.50 0.035], ...
    'String',sprintf( ...
    '%d tracked ridges | %d observations',nR,n), ...
    'EdgeColor','none', ...
    'HorizontalAlignment','center', ...
    'FontSize',10, ...
    'FontWeight','normal');

% =========================================================
% PANEL A - SEASONAL EVOLUTION
% =========================================================

hold(ax1,'on');
box(ax1,'on');

hObs = scatter( ...
    ax1,dateNum,snow,14,WH,'filled', ...
    'MarkerFaceAlpha',0.55, ...
    'MarkerEdgeColor','none');

hMean = plot( ...
    ax1,dates,meanDate,'-o', ...
    'Color',observedColor, ...
    'MarkerFaceColor',observedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

hPred = plot( ...
    ax1,dates,predDate,'--s', ...
    'Color',predictedColor, ...
    'MarkerFaceColor',predictedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

title(ax1,'Seasonal evolution', ...
    'FontWeight','normal');

legend(ax1, ...
    [hObs hMean hPred], ...
    {'Individual observations', ...
     'Observed mean', ...
     'LORO prediction'}, ...
    'Location','northwest', ...
    'FontSize',9, ...
    'Box','off');

xlim(ax1,datenum([dateStart dateEnd]));

ticks = dateStart:calmonths(1):dateEnd;

ax1.XTick = datenum(ticks);

datetick(ax1,'x','mmm', ...
    'keepticks','keeplimits');

colormap(ax1,cmap);
clim(ax1,WHlimits);

xlabel(ax1,'Date');
ylabel(ax1,'Snow accumulation (cm)');

% =========================================================
% PANEL B - EVOLUTION SINCE RIDGE REFERENCE
% =========================================================

hold(ax2,'on');
box(ax2,'on');

scatter( ...
    ax2,age,snow,14,WH,'filled', ...
    'MarkerFaceAlpha',0.55, ...
    'MarkerEdgeColor','none');

plot( ...
    ax2,ageCenters,meanAge,'-o', ...
    'Color',observedColor, ...
    'MarkerFaceColor',observedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

plot( ...
    ax2,ageCenters,predAge,'--s', ...
    'Color',predictedColor, ...
    'MarkerFaceColor',predictedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

xlim(ax2,[0 240]);

colormap(ax2,cmap);
clim(ax2,WHlimits);

xlabel(ax2,'Days since reference scan');

ylabel(ax2,'Snow accumulation (cm)');

title(ax2,'Evolution since reference', ...
    'FontWeight','normal');

cb1 = colorbar(ax2,'eastoutside');

cb1.Label.String = 'Sail width / height';
cb1.FontSize = 9;

% =========================================================
% PANEL C - SAIL GEOMETRY
% =========================================================

hold(ax3,'on');
box(ax3,'on');

scatter( ...
    ax3,W,H,12,snow,'filled', ...
    'MarkerFaceAlpha',0.65, ...
    'MarkerEdgeColor','none');

colormap(ax3,cmap);
clim(ax3,snowColorLimits);

xlabel(ax3,'Sail width (m)');
ylabel(ax3,'Sail height (m)');

title(ax3,'Sail geometry', ...
    'FontWeight','normal');

% ---------------------------------------------------------
% CONSTANT WIDTH-TO-HEIGHT LINES
% ---------------------------------------------------------

xmax = ceil(max(W)+1);
ymax = ceil(max(H));

xlineVals = linspace(0,xmax,300);

whLines = [4 8 12 16];

for j = 1:numel(whLines)

    rr = whLines(j);

    ylineVals = xlineVals/rr;

    valid = ...
        ylineVals>=0 & ...
        ylineVals<=ymax;

    plot( ...
        ax3,xlineVals(valid), ...
        ylineVals(valid),'--', ...
        'Color',[0.45 0.45 0.45], ...
        'LineWidth',0.9);

    ylab = 0.92*ymax;
    xlab = rr*ylab;

    if xlab>0.92*xmax

        xlab = 0.92*xmax;
        ylab = xlab/rr;

    end

    text( ...
        ax3,xlab,ylab, ...
        sprintf('%d',rr), ...
        'FontSize',8, ...
        'Color',[0.30 0.30 0.30], ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'BackgroundColor','w', ...
        'Margin',1);

end

xlim(ax3,[0 xmax]);
ylim(ax3,[0 ymax]);

% ---------------------------------------------------------
% SNOW COLORBAR
% ---------------------------------------------------------

cb2 = colorbar(ax3,'eastoutside');

cb2.Label.String = ...
    'Snow accumulation (cm)';

cb2.FontSize = 9;

% ---------------------------------------------------------
% MODEL STATISTICS ANNOTATION
% ---------------------------------------------------------

txt = sprintf([ ...
    'LORO CV R^2\n' ...
    'Time: %.2f\n' ...
    'Width / height: %.2f\n' ...
    'Time + width / height: %.2f'], ...
    CVR2(1),CVR2(2),CVR2(3));

text( ...
    ax3,0.97,0.018,txt, ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom', ...
    'FontSize',8, ...
    'Margin',2);

% =========================================================
% COMMON SNOW AXIS LIMITS
% =========================================================

allSnow = [ ...
    snow; ...
    meanDate; ...
    predDate; ...
    meanAge; ...
    predAge];

allSnow = allSnow(isfinite(allSnow));

snowLimits = [ ...
    min(0,floor(min(allSnow)/5)*5), ...
    ceil(max(allSnow)/5)*5];

if snowLimits(2)<=snowLimits(1)

    snowLimits(2) = snowLimits(1)+5;

end

ylim(ax1,snowLimits);
ylim(ax2,snowLimits);

% =========================================================
% COMMON FORMATTING
% =========================================================

for ax = [ax1 ax2 ax3]

    grid(ax,'on');

    set(ax, ...
        'FontSize',10, ...
        'TickDir','in', ...
        'TickLength',[0.012 0.012], ...
        'LineWidth',0.8, ...
        'Layer','top');

end

% =========================================================
% PARAMETRIC FIGURE LAYOUT
% =========================================================

layout.leftMargin       = 0.060;
layout.rightMargin      = 0.079;
layout.bottomMargin     = 0.190;
layout.topMargin        = 0.145;

layout.panelGap         = 0.058;
layout.afterColorbarGap = 0.075;

layout.colorbarGap      = 0.010;
layout.colorbarWidth    = 0.010;

layout.panelWeights = [1.00 0.89 0.75];

freeWidth = ...
    1-layout.leftMargin-layout.rightMargin ...
    -layout.panelGap-layout.afterColorbarGap ...
    -2*layout.colorbarGap ...
    -2*layout.colorbarWidth;

assert(freeWidth>0, ...
    'Invalid figure layout dimensions.');

panelWidths = ...
    freeWidth*layout.panelWeights/ ...
    sum(layout.panelWeights);

panelBottom = layout.bottomMargin;

panelHeight = ...
    1-layout.bottomMargin-layout.topMargin;

x1 = layout.leftMargin;

x2 = x1+panelWidths(1)+layout.panelGap;

xCB1 = ...
    x2+panelWidths(2)+layout.colorbarGap;

x3 = ...
    xCB1+layout.colorbarWidth+ ...
    layout.afterColorbarGap;

xCB2 = ...
    x3+panelWidths(3)+layout.colorbarGap;

pos1 = [ ...
    x1 panelBottom panelWidths(1) panelHeight];

pos2 = [ ...
    x2 panelBottom panelWidths(2) panelHeight];

pos3 = [ ...
    x3 panelBottom panelWidths(3) panelHeight];

posCB1 = [ ...
    xCB1 panelBottom ...
    layout.colorbarWidth panelHeight];

posCB2 = [ ...
    xCB2 panelBottom ...
    layout.colorbarWidth panelHeight];

% Apply colorbar positions before restoring axes.

drawnow;

set( ...
    [ax1 ax2 ax3], ...
    'Units','normalized', ...
    'PositionConstraint','innerposition');

set( ...
    [cb1 cb2], ...
    'Units','normalized');

cb1.Position = posCB1;
cb2.Position = posCB2;

ax1.Position = pos1;
ax2.Position = pos2;
ax3.Position = pos3;

% =========================================================
% PANEL LABELS
% =========================================================

labelX = -0.125;
labelY = 1.02;

text(ax1,labelX,labelY,'(a)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

text(ax2,labelX,labelY,'(b)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

text(ax3,labelX,labelY,'(c)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

% =========================================================
% SAVE FIGURE
% =========================================================

if saveFigure
    exportgraphics( ...
        fig,outputFile,'Resolution',300);
end

% =========================================================
% REPORT
% =========================================================

fprintf('\n====================================================\n');
fprintf('FWHM - SNOW MODEL FIGURE\n');
fprintf('====================================================\n');

fprintf('Ridges:       %d\n',nR);
fprintf('Observations: %d\n',n);

fprintf('Time-only CV R2:     %.4f\n',CVR2(1));
fprintf('Corrected W/H CV R2: %.4f\n',CVR2(2));
fprintf('Combined CV R2:      %.4f\n',CVR2(3));

if saveFigure
    fprintf('\nFigure saved:\n%s\n',outputFile);
else
    fprintf('\nFigure displayed but NOT saved (saveFigure = false).\n');
end

fprintf('\nModel was fitted and saved in the first step.\n');
