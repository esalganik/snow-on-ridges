
%% DIAGNOSTIC: ICE-TYPE MODEL SENSITIVITY
%
% Compare:
%
% MODEL 1 (original):
%   Snow = b0 + b1*season + b2*W/H
%
% MODEL 2 (ice-type intercept):
%   Snow = b0 + b1*season + b2*W/H + b3*SYI
%
% SYI = 1 for second-year ice, 0 for first-year ice.
%
% Both models:
%   - Same 385 observations and 43 ridges
%   - Unweighted OLS fitting
%   - Leave-one-ridge-out cross-validation
%   - Ridge-balanced performance metrics
%   - Same May regional crossing population
%   - Same original W/H support restrictions
%   - Negative regional predictions clipped to zero
%
% No input files are modified.
% No output files or figures are created.

clear;
clc;

%% 1. Paths

projectDir = fileparts(fileparts(mfilename('fullpath')));

trackedFile = fullfile(projectDir, ...
    'processed','ridge_width_corrected.mat');

regionalFile = fullfile(projectDir, ...
    'processed','regional', ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

assert(isfile(trackedFile), ...
    'Missing tracked file: %s',trackedFile);

assert(isfile(regionalFile), ...
    'Missing regional file: %s',regionalFile);

%% 2. Load tracked-ridge observations

A = load(trackedFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = {'RidgeID','SeasonDay','WH_min', ...
    'Snow30_cm','QCpass','IceType', ...
    'W_min_m','H_A35_m','AgeDays', ...
    'DateNum','WH_A35','ScanIndex'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Tracked dataset is missing required variables.');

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

nObs = height(T);
nR = numel(ids);

assert(nObs==385 && nR==43, ...
    'Expected 385 observations from 43 ridges.');

%% 3. Define both regression models

season = double(T.SeasonDay(:))/100;
wh = double(T.WH_min(:));
snow = double(T.Snow30_cm(:));

ice = upper(strtrim(string(T.IceType)));

assert(all(ice=="FYI" | ice=="SYI"), ...
    'Unexpected tracked ice type.');

isSYI = double(ice=="SYI");

% Original pooled model
X1 = [ones(nObs,1),season,wh];

% Alternative with an SYI intercept offset
X2 = [ones(nObs,1),season,wh,isSYI];

%% 4. Ridge groups by initial height

groupNames = [
    "FYI < 1 m"
    "FYI >= 1 m"
    "SYI"
];

ridgeGroup = nan(nR,1);

for k = 1:nR

    ii = find(ridge==ids(k));
    first = ii(1);

    initialH = double(T.H_A35_m(first));

    if ice(first)=="SYI"

        ridgeGroup(k)=3;

    elseif initialH<1

        ridgeGroup(k)=1;

    else

        ridgeGroup(k)=2;

    end
end

fprintf('\n============================================\n');
fprintf('ICE-TYPE MODEL SENSITIVITY\n');
fprintf('============================================\n');

fprintf('Observations: %d\n',nObs);
fprintf('Ridges:       %d\n',nR);

for g = 1:3
    fprintf('%-14s: %d ridges\n', ...
        groupNames(g),nnz(ridgeGroup==g));
end

%% 5. Full-sample regression coefficients

b1 = X1\snow;
b2 = X2\snow;

fprintf('\n============================================\n');
fprintf('FULL-SAMPLE COEFFICIENTS\n');
fprintf('============================================\n');

fprintf('\nOriginal pooled model:\n');
fprintf('Intercept: %+.6f\n',b1(1));
fprintf('Season:    %+.6f\n',b1(2));
fprintf('W/H:       %+.6f\n',b1(3));

fprintf('\nIce-type intercept model:\n');
fprintf('Intercept: %+.6f\n',b2(1));
fprintf('Season:    %+.6f\n',b2(2));
fprintf('W/H:       %+.6f\n',b2(3));
fprintf('SYI offset:%+.6f cm\n',b2(4));

bReference = [-15.587402;7.757585;2.755804];

if max(abs(b1-bReference))>0.01
    warning('Original regression coefficients not reproduced.');
end

%% 6. Leave-one-ridge-out predictions

pred1 = nan(nObs,1);
pred2 = nan(nObs,1);

for k = 1:nR

    test = ridge==ids(k);
    train = ~test;

    fit1 = X1(train,:)\snow(train);
    fit2 = X2(train,:)\snow(train);

    pred1(test) = X1(test,:)*fit1;
    pred2(test) = X2(test,:)*fit2;

end

assert(all(isfinite(pred1)) && all(isfinite(pred2)), ...
    'Nonfinite cross-validation predictions.');

% Positive error = overprediction
err1 = pred1-snow;
err2 = pred2-snow;

%% 7. Ridge-balanced overall validation

% Each ridge has equal total weight.

w = zeros(nObs,1);

for k = 1:nR

    ii = ridge==ids(k);

    w(ii) = 1/(nR*nnz(ii));

end

meanSnow = sum(w.*snow);
SST = sum(w.*(snow-meanSnow).^2);

RMSE1 = sqrt(sum(w.*err1.^2));
RMSE2 = sqrt(sum(w.*err2.^2));

R2_1 = 1-sum(w.*err1.^2)/SST;
R2_2 = 1-sum(w.*err2.^2)/SST;

bias1 = sum(w.*err1);
bias2 = sum(w.*err2);

fprintf('\n============================================\n');
fprintf('OVERALL LORO PERFORMANCE\n');
fprintf('============================================\n');

fprintf('                  Pooled       Ice-type\n');
fprintf('CV R2          %10.4f     %10.4f\n',R2_1,R2_2);
fprintf('CV RMSE cm     %10.4f     %10.4f\n',RMSE1,RMSE2);
fprintf('CV bias cm     %+10.4f     %+10.4f\n',bias1,bias2);

fprintf('\nChanges with ice-type predictor:\n');
fprintf('Delta R2:      %+.4f\n',R2_2-R2_1);
fprintf('Delta RMSE:    %+.4f cm\n',RMSE2-RMSE1);

if abs(R2_1-0.616973)>0.01 || ...
        abs(RMSE1-7.6829)>0.2
    warning('Original LORO performance not reproduced.');
end

%% 8. Class-specific validation

fprintf('\n============================================\n');
fprintf('CLASS-SPECIFIC LORO PERFORMANCE\n');
fprintf('============================================\n');

fprintf(['Group             Ridges   ' ...
    'Pooled bias  Type bias   ' ...
    'Pooled RMSE  Type RMSE\n']);

for g = 1:3

    groupIDs = ids(ridgeGroup==g);

    ii = ismember(ridge,groupIDs);

    groupRidge = ridge(ii);

    e1 = err1(ii);
    e2 = err2(ii);

    % Equal total weight for each ridge in group
    wg = zeros(nnz(ii),1);

    for k = 1:numel(groupIDs)

        jj = groupRidge==groupIDs(k);

        wg(jj) = 1/(numel(groupIDs)*nnz(jj));

    end

    gb1 = sum(wg.*e1);
    gb2 = sum(wg.*e2);

    gr1 = sqrt(sum(wg.*e1.^2));
    gr2 = sqrt(sum(wg.*e2.^2));

    fprintf('%-16s %5d      %+8.2f    %+8.2f   %9.2f   %9.2f\n', ...
        char(groupNames(g)),numel(groupIDs), ...
        gb1,gb2,gr1,gr2);

end

%% 9. Load regional May 2020 crossings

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

targetDate = datetime(2020,5,10);
seasonStart = datetime(2019,10,1);

regionalDates = dateshift(datetime(R.Date), ...
    'start','day');

subR = R(regionalDates==targetDate,:);

assert(~isempty(subR), ...
    'May 2020 regional survey not found.');

sid = unique(double(subR.ScanIndex));

assert(numel(sid)==1, ...
    'Expected one May regional scan.');

Lkm = sum(double(subR.ValidTransect_km));

assert(Lkm>0 && isfinite(Lkm), ...
    'Invalid transect length.');

%% 10. Original A17 W/H support limits

trainWH = double(T.WH_min);

FYIwh = trainWH(ice=="FYI");
SYIwh = trainWH(ice=="SYI");

FYIlimits = [min(FYIwh),max(FYIwh)];
SYIlimits = [min(SYIwh),max(SYIwh)];

cScan = double(C.ScanIndex);
cIce = upper(strtrim(string(C.IceType)));
cWH = double(C.WHMin);
cH = double(C.Height_m);

qc = logical(C.QCPass) & ...
    isfinite(cWH) & cWH>0 & ...
    isfinite(cH) & cH>=0.6 & ...
    cScan==sid;

supportedFYI = qc & cIce=="FYI" & ...
    cWH>=FYIlimits(1) & cWH<=FYIlimits(2);

supportedSYI = qc & cIce=="SYI" & ...
    cWH>=SYIlimits(1) & cWH<=SYIlimits(2);

regionalWH = [
    cWH(supportedFYI)
    cWH(supportedSYI)
];

regionalSYI = [
    zeros(nnz(supportedFYI),1)
    ones(nnz(supportedSYI),1)
];

nFYI = nnz(supportedFYI);
nSYI = nnz(supportedSYI);
nSupported = nFYI+nSYI;

assert(nSupported>0, ...
    'No supported regional crossings.');

clear C cScan cIce cWH cH qc ...
    supportedFYI supportedSYI

regionalSeason = days(targetDate-seasonStart)/100;

fprintf('\n============================================\n');
fprintf('MAY 2020 REGIONAL POPULATION\n');
fprintf('============================================\n');

fprintf('FYI crossings:     %d\n',nFYI);
fprintf('SYI crossings:     %d\n',nSYI);
fprintf('Total supported:   %d\n',nSupported);
fprintf('Valid transect:    %.2f km\n',Lkm);

%% 11. Apply both fitted models
%
% Regional membership and W/H support are identical
% for both models.
%
% Clip negative regional predictions to zero,
% matching the original regional application.

regionalX1 = [ ...
    ones(nSupported,1), ...
    regionalSeason*ones(nSupported,1), ...
    regionalWH(:) ...
];

% Rebuild the ice-type indicator as an explicit column vector.
regionalSYI = [zeros(nFYI,1); ones(nSYI,1)];

assert(size(regionalX1,1)==numel(regionalSYI), ...
    'Regional design matrix and SYI indicator have different lengths.');

regionalX2 = [regionalX1,regionalSYI(:)];

regionalPred1 = max(regionalX1*b1,0);
regionalPred2 = max(regionalX2*b2,0);

mean1 = mean(regionalPred1);
mean2 = mean(regionalPred2);

% 30 m nominal window coverage
f = nSupported/Lkm*0.030;

eq1 = f*mean1;
eq2 = f*mean2;

fprintf('\n============================================\n');
fprintf('MAY REGIONAL SNOW ACCUMULATION\n');
fprintf('============================================\n');

fprintf('                         Pooled       Ice-type\n');
fprintf('Mean snow (cm)       %10.4f     %10.4f\n',mean1,mean2);
fprintf('Coverage (%%)         %10.4f     %10.4f\n',100*f,100*f);
fprintf('Regional eq. (cm)    %10.4f     %10.4f\n',eq1,eq2);

fprintf('\nChange in May accumulation:\n');
fprintf('%+.4f cm (%+.2f%%)\n', ...
    mean2-mean1,100*(mean2-mean1)/mean1);

fprintf('\nChange in regional-equivalent accumulation:\n');
fprintf('%+.4f cm\n',eq2-eq1);

if abs(mean1-18.6580)>0.25
    warning(['Original May accumulation not reproduced. ' ...
        'Check dataset consistency.']);
end

%% 12. FYI and SYI regional predictions

fprintf('\n============================================\n');
fprintf('REGIONAL PREDICTIONS BY ICE TYPE\n');
fprintf('============================================\n');

fprintf(['Ice     Crossings   Fraction   ' ...
    'Pooled cm   Type cm    Change cm\n']);

for g = 0:1

    ii = regionalSYI==g;

    if g==0
        name = 'FYI';
    else
        name = 'SYI';
    end

    m1 = mean(regionalPred1(ii));
    m2 = mean(regionalPred2(ii));

    fprintf('%-5s %10d   %7.2f%%  %9.3f  %9.3f  %+9.3f\n', ...
        name,nnz(ii),100*mean(ii), ...
        m1,m2,m2-m1);

end

%% 13. Summary

fprintf('\n============================================\n');
fprintf('DIAGNOSTIC SUMMARY\n');
fprintf('============================================\n');

fprintf('Original CV R2: %.4f\n',R2_1);
fprintf('Ice-type CV R2: %.4f\n',R2_2);

fprintf('Original RMSE:  %.3f cm\n',RMSE1);
fprintf('Ice-type RMSE:  %.3f cm\n',RMSE2);

fprintf('SYI fitted offset: %+.3f cm\n',b2(4));

fprintf('May regional change: %+.3f cm\n',mean2-mean1);
fprintf('Regional eq. change: %+.3f cm\n',eq2-eq1);

fprintf('\nImportant:\n');
fprintf(['The alternative model is a diagnostic, ' ...
    'not an independently validated replacement.\n']);

fprintf(['Regional support and crossing selection ' ...
    'were held fixed.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
