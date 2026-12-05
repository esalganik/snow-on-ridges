
%% DIAGNOSTIC: REGIONAL LEAVE-ONE-RIDGE-OUT STABILITY
%
% Read-only diagnostic for the May 2020 regional
% snow-accumulation estimate.
%
% Reproduces:
%   A11: unweighted OLS, predictors SeasonDay/100 + WH_min
%   A17: regional QC, FYI/SYI W/H support, clipping at 0
%
% For each of 43 tracked ridges:
%   - Exclude all observations from that ridge
%   - Refit the regression
%   - Predict May regional accumulation
%
% Regional crossings and their eligibility remain fixed
% at the full-sample baseline selection.
%
% NO SAVE, EXPORT, OR MODIFICATION OF INPUT FILES.

clear;
clc;

%% Paths

projectDir = fileparts(fileparts(mfilename('fullpath')));

trackedFile = fullfile(projectDir, ...
    'processed','ridge_width_corrected.mat');

regionalFile = fullfile(projectDir, ...
    'processed','regional', ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

assert(isfile(trackedFile), ...
    'Missing tracked-ridge file: %s',trackedFile);

assert(isfile(regionalFile), ...
    'Missing regional file: %s',regionalFile);

%% Load tracked observations

A = load(trackedFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = {'RidgeID','SeasonDay','WH_min', ...
    'Snow30_cm','QCpass','IceType', ...
    'W_min_m','H_A35_m','AgeDays','DateNum', ...
    'WH_A35'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Tracked dataset is missing expected A10 fields.');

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
        keep(ii) = true;
    end
end

T = sortrows(T(keep,:),{'RidgeID','ScanIndex'});

ridge = double(T.RidgeID(:));
ids = unique(ridge);

t = double(T.SeasonDay(:))/100;
wh = double(T.WH_min(:));
snow = double(T.Snow30_cm(:));

X = [ones(height(T),1),t,wh];

fprintf('\n============================================\n');
fprintf('REGIONAL LEAVE-ONE-RIDGE-OUT DIAGNOSTIC\n');
fprintf('============================================\n');

fprintf('Tracked observations: %d\n',height(T));
fprintf('Physical ridges:      %d\n',numel(ids));

assert(height(T)==385 && numel(ids)==43, ...
    'Tracked dataset differs from expected 385/43.');

%% Full-sample regression

betaFull = X\snow;

fprintf('\nFULL-SAMPLE COEFFICIENTS\n');
fprintf('Intercept: %10.6f\n',betaFull(1));
fprintf('Season:    %10.6f\n',betaFull(2));
fprintf('W/H:       %10.6f\n',betaFull(3));

% A17 original validated coefficients
betaReference = [-15.587402;7.757585;2.755804];

fprintf('\nDifference from original A17 coefficients:\n');
disp(betaFull-betaReference);

if max(abs(betaFull-betaReference))>0.01
    warning(['Full-sample coefficients differ from A17. ' ...
        'Check dataset/version consistency.']);
end

%% Fixed training W/H support, as in A17

iceNames = ["FYI";"SYI"];

trainIce = string(T.IceType);
trainWH = double(T.WH_min);

WHLimits = nan(2,2);

for k = 1:2
    w = trainWH(trainIce==iceNames(k));
    WHLimits(k,:) = [min(w),max(w)];
end

fprintf('\nTraining W/H support:\n');
fprintf('FYI: %.3f - %.3f\n',WHLimits(1,:));
fprintf('SYI: %.3f - %.3f\n',WHLimits(2,:));

%% Load regional data

A = load(regionalFile, ...
    'CorrectedCrossings','RegionalSummary');

C = A.CorrectedCrossings;
R = A.RegionalSummary;
clear A

requiredC = {'ScanIndex','IceType','WHMin', ...
    'Height_m','QCPass'};

requiredR = {'ScanIndex','Date','ValidTransect_km'};

assert(all(ismember(requiredC,C.Properties.VariableNames)));
assert(all(ismember(requiredR,R.Properties.VariableNames)));

%% Identify May 10 regional scan

targetDate = datetime(2020,5,10);
season0 = datetime(2019,10,1);

regionalDates = dateshift(datetime(R.Date),'start','day');

subR = R(regionalDates==targetDate,:);

assert(~isempty(subR),'May 10 regional survey missing.');

scans = unique(double(subR.ScanIndex));

assert(numel(scans)==1, ...
    'Expected exactly one May 10 regional scan.');

sid = scans(1);

Lkm = sum(double(subR.ValidTransect_km));

assert(isfinite(Lkm) && Lkm>0, ...
    'Invalid regional transect length.');

%% Select regional crossings

cScan = double(C.ScanIndex);
cIce = string(C.IceType);
cWH = double(C.WHMin);
cH = double(C.Height_m);

qc = logical(C.QCPass) & ...
    isfinite(cWH) & cWH>0 & ...
    isfinite(cH) & cH>=0.6 & ...
    cScan==sid;

supported = false(height(C),1);

for k = 1:2

    ii = qc & cIce==iceNames(k);

    supported(ii) = ...
        cWH(ii)>=WHLimits(k,1) & ...
        cWH(ii)<=WHLimits(k,2);

end

regionalWH = cWH(supported);

% Release full crossing table before refitting.
nRegional = numel(regionalWH);
nQC = nnz(qc);

clear C cScan cIce cWH cH qc supported

assert(nRegional>0,'No supported regional crossings.');

season = days(targetDate-season0)/100;

fprintf('\nMAY 10 REGIONAL POPULATION\n');
fprintf('QC crossings:        %d\n',nQC);
fprintf('Supported crossings: %d\n',nRegional);
fprintf('Support fraction:    %.2f%%\n', ...
    100*nRegional/nQC);
fprintf('Valid transect:      %.2f km\n',Lkm);

%% Efficient regional prediction
%
% For a linear model beta0 + beta1*t + beta2*WH,
% before zero clipping, mean prediction depends
% only on mean WH.
%
% However A17 clips negative predictions to zero,
% so evaluate the actual crossing distribution.

predictRegional = @(b) mean(max( ...
    b(1)+b(2)*season+b(3)*regionalWH,0));

%% Full-sample regional prediction

snowFull = predictRegional(betaFull);

f = nRegional/Lkm*0.030;
equivFull = f*snowFull;

fprintf('\nBASELINE MAY 2020\n');
fprintf('Mean accumulation:   %.4f cm\n',snowFull);
fprintf('Nominal coverage:    %.2f%%\n',100*f);
fprintf('Regional equivalent: %.4f cm\n',equivFull);

referenceSnow = 18.66;

fprintf('Difference from 18.66 cm: %+.4f cm\n', ...
    snowFull-referenceSnow);

if abs(snowFull-referenceSnow)>0.25
    warning(['Baseline differs substantially from published ' ...
        'May estimate. Check input versions before ' ...
        'interpreting LORO results.']);
end

%% Leave one physical ridge out at a time

nR = numel(ids);

betaLOO = nan(nR,3);
regionalSnowLOO = nan(nR,1);
regionalEquivLOO = nan(nR,1);
nRemoved = nan(nR,1);

for k = 1:nR

    test = ridge==ids(k);
    train = ~test;

    nRemoved(k) = nnz(test);

    % Same unweighted OLS as A11
    b = X(train,:)\snow(train);

    betaLOO(k,:) = b(:)';

    regionalSnowLOO(k) = predictRegional(b);

    regionalEquivLOO(k) = f*regionalSnowLOO(k);

end

deltaSnow = regionalSnowLOO-snowFull;
deltaWH = betaLOO(:,3)-betaFull(3);

%% Summary

fprintf('\n============================================\n');
fprintf('REGIONAL PREDICTION STABILITY\n');
fprintf('============================================\n');

fprintf('Full fit:       %.4f cm\n',snowFull);
fprintf('LOO mean:       %.4f cm\n',mean(regionalSnowLOO));
fprintf('LOO minimum:    %.4f cm\n',min(regionalSnowLOO));
fprintf('LOO maximum:    %.4f cm\n',max(regionalSnowLOO));
fprintf('LOO std:        %.4f cm\n',std(regionalSnowLOO));
fprintf('Max |change|:   %.4f cm\n',max(abs(deltaSnow)));

fprintf('\nW/H COEFFICIENT STABILITY\n');
fprintf('Full coefficient: %.6f\n',betaFull(3));
fprintf('LOO minimum:      %.6f\n',min(betaLOO(:,3)));
fprintf('LOO maximum:      %.6f\n',max(betaLOO(:,3)));
fprintf('Max |change|:     %.6f\n',max(abs(deltaWH)));

fprintf('\nREGIONAL EQUIVALENT\n');
fprintf('Full fit:       %.4f cm\n',equivFull);
fprintf('LOO minimum:    %.4f cm\n',min(regionalEquivLOO));
fprintf('LOO maximum:    %.4f cm\n',max(regionalEquivLOO));

%% Most influential ridges

[~,order] = sort(abs(deltaSnow),'descend');

fprintf('\n============================================\n');
fprintf('TEN MOST INFLUENTIAL RIDGES\n');
fprintf('============================================\n');

fprintf(['Ridge   Nobs    DeltaSnow(cm)  ' ...
    'LOO Snow(cm)    Delta WH beta\n']);

for j = 1:min(10,nR)

    k = order(j);

    fprintf('R%-5d %5d     %+10.4f      %10.4f       %+9.5f\n', ...
        ids(k),nRemoved(k),deltaSnow(k), ...
        regionalSnowLOO(k),deltaWH(k));

end

%% Diagnostic flags

fprintf('\n============================================\n');
fprintf('INTERPRETATION\n');
fprintf('============================================\n');

maxChange = max(abs(deltaSnow));

fprintf('Maximum relative change: %.2f%%\n', ...
    100*maxChange/max(snowFull,eps));

if all(betaLOO(:,3)>0)
    fprintf('W/H coefficient remains positive in all fits.\n');
else
    fprintf('WARNING: W/H coefficient changes sign.\n');
end

fprintf(['Regional membership and coverage were ' ...
    'held fixed across fits.\n']);

fprintf(['This is influence sensitivity, NOT ' ...
    'independent validation or a confidence interval.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
