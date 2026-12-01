
%% DIAGNOSTIC: HYDROSTATIC CORRECTION SENSITIVITY
%
% Tests the effect of hydrostatic assumptions on:
%  1. Tracked-ridge snow accumulation
%  2. Regression coefficients
%  3. Ridge-balanced LORO validation
%  4. May 2020 regional predictions
%
% Uses existing processed snow accumulation.
% Does not independently estimate physical ridge sinking.
%
% No files saved or modified.

clear;
clc;

%% 1. Files and constants

root = fileparts(fileparts(mfilename('fullpath')));

trackedFile = fullfile(root, ...
    'processed','ridge_width_corrected.mat');

regionalFile = fullfile(root, ...
    'processed','regional', ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

assert(isfile(trackedFile),'Missing tracked dataset.');
assert(isfile(regionalFile),'Missing regional dataset.');

rhoW = 1024;
seasonStart = datetime(2019,10,1);
densityStart = datetime(2019,8,1);
targetDate = datetime(2020,5,10);

%% 2. Load tracked observations

A = load(trackedFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = {'RidgeID','SeasonDay','WH_min', ...
    'Snow30_cm','QCpass','IceType', ...
    'W_min_m','H_A35_m','AgeDays', ...
    'DateNum','WH_A35','ScanIndex'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Missing expected fields.');

valid = logical(T.QCpass) & ...
    isfinite(T.RidgeID) & ...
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
    q = T.RidgeID==ids0(k);
    if nnz(q)>=2
        keep(q)=true;
    end
end

T = sortrows(T(keep,:), ...
    {'RidgeID','ScanIndex'});

ridge = double(T.RidgeID(:));
ids = unique(ridge);
nR = numel(ids);
n = height(T);

assert(n==385 && nR==43, ...
    'Expected 385 observations and 43 ridges.');

season = double(T.SeasonDay(:))/100;
WH = double(T.WH_min(:));
snowOriginal = double(T.Snow30_cm(:));

date = datetime(double(T.DateNum(:)), ...
    'ConvertFrom','datenum');

ice = upper(strtrim(string(T.IceType(:))));

assert(all(ice=="FYI" | ice=="SYI"), ...
    'Unexpected ice type.');

X = [ones(n,1),season,WH];

%% 3. Reconstruct the uncorrected freeboard signal
%
% Published correction:
%   snow = max(0, Delta_f) * rhoW/(rhoW-rhoS)
%
% Density is constant across an individual survey.
%
% Therefore the already-corrected response can be
% divided by its original correction factor.
%
% This reconstructs the nonnegative mean freeboard
% change, not the full signed freeboard profile.

densityDay = days(date-densityStart);

rhoOriginal = 239.78 + 0.35*densityDay;

assert(all(rhoOriginal>0 & rhoOriginal<rhoW), ...
    'Invalid original snow densities.');

factorOriginal = rhoW./(rhoW-rhoOriginal);

freeboardSignal = snowOriginal./factorOriginal;

assert(all(isfinite(freeboardSignal)), ...
    'Nonfinite reconstructed freeboard signal.');

%% 4. Alternative correction assumptions
%
% Scenario 1 reproduces original processing.
%
% Scenarios 2-4 change assumed snow density
% but retain full hydrostatic compensation.
%
% Scenarios 5-6 test weaker compensation:
%
% F(alpha) = 1 + alpha*(F_original-1)
%
% alpha=0: no compensation
% alpha=1: original full compensation
%
% These are assumption tests, NOT measured sinking
% fractions or confidence intervals.

names = { ...
    'Original seasonal density', ...
    'Fixed snow density 250', ...
    'Fixed snow density 300', ...
    'Fixed snow density 350', ...
    'Half hydrostatic compensation', ...
    'No hydrostatic compensation'};

nCases = numel(names);

factors = zeros(n,nCases);

factors(:,1) = factorOriginal;

factors(:,2) = rhoW/(rhoW-250);
factors(:,3) = rhoW/(rhoW-300);
factors(:,4) = rhoW/(rhoW-350);

factors(:,5) = 1+0.5*(factorOriginal-1);
factors(:,6) = 1;

snowCases = freeboardSignal.*factors;

assert(max(abs(snowCases(:,1)-snowOriginal))<1e-8, ...
    'Failed to reconstruct original response.');

%% 5. Ridge-balanced observation weights

w = zeros(n,1);

for k = 1:nR
    q = ridge==ids(k);
    w(q) = 1/(nR*nnz(q));
end

%% 6. Refit regression for each scenario

beta = nan(3,nCases);
cvR2 = nan(nCases,1);
cvRMSE = nan(nCases,1);
cvBias = nan(nCases,1);

ridgeMean = nan(nCases,1);

for s = 1:nCases

    y = snowCases(:,s);

    beta(:,s) = X\y;

    predicted = nan(n,1);

    for k = 1:nR

        test = ridge==ids(k);
        train = ~test;

        b = X(train,:)\y(train);

        predicted(test) = X(test,:)*b;

    end

    e = predicted-y;

    ybar = sum(w.*y);
    SST = sum(w.*(y-ybar).^2);

    cvRMSE(s) = sqrt(sum(w.*e.^2));
    cvR2(s) = 1-sum(w.*e.^2)/SST;
    cvBias(s) = sum(w.*e);

    ridgeMean(s) = sum(w.*y);
end

%% 7. Verify original regression

referenceBeta = [-15.587402;7.757585;2.755804];

assert(max(abs(beta(:,1)-referenceBeta))<0.01, ...
    'Original regression coefficients not reproduced.');

assert(abs(cvR2(1)-0.616973)<0.01, ...
    'Original cross-validation R2 not reproduced.');

assert(abs(cvRMSE(1)-7.6829)<0.2, ...
    'Original cross-validation RMSE not reproduced.');

fprintf('\n');
fprintf('============================================\n');
fprintf('HYDROSTATIC CORRECTION SENSITIVITY\n');
fprintf('============================================\n');

fprintf('Tracked ridges: %d\n',nR);
fprintf('Observations: %d\n',n);

fprintf('Original snow density: %.2f to %.2f kg/m3\n', ...
    min(rhoOriginal),max(rhoOriginal));

fprintf('Original correction factor: %.4f to %.4f\n', ...
    min(factorOriginal),max(factorOriginal));

%% 8. Tracked-ridge results

fprintf('\n');
fprintf('============================================\n');
fprintf('TRACKED-RIDGE RESULTS\n');
fprintf('============================================\n');

fprintf('%-34s %9s %9s %9s\n', ...
    'Scenario','Mean cm','CV R2','RMSE cm');

for s = 1:nCases
    fprintf('%-34s %9.3f %9.4f %9.3f\n', ...
        names{s},ridgeMean(s),cvR2(s),cvRMSE(s));
end

fprintf('\nREGRESSION COEFFICIENTS\n');

fprintf('%-34s %10s %10s %10s\n', ...
    'Scenario','Intercept','Season','WH');

for s = 1:nCases

    fprintf('%-34s %+10.3f %+10.3f %+10.3f\n', ...
        names{s},beta(1,s),beta(2,s),beta(3,s));

end

%% 9. Load May regional crossings

A = load(regionalFile, ...
    'CorrectedCrossings','RegionalSummary');

C = A.CorrectedCrossings;
R = A.RegionalSummary;
clear A

requiredC = {'ScanIndex','IceType', ...
    'WHMin','Height_m','QCPass'};

requiredR = {'ScanIndex','Date','ValidTransect_km'};

assert(all(ismember(requiredC, ...
    C.Properties.VariableNames)), ...
    'Regional crossing columns missing.');

assert(all(ismember(requiredR, ...
    R.Properties.VariableNames)), ...
    'Regional summary columns missing.');

regionalDates = dateshift(datetime(R.Date), ...
    'start','day');

subR = R(regionalDates==targetDate,:);

assert(~isempty(subR),'May regional scan not found.');

sid = unique(double(subR.ScanIndex));

assert(numel(sid)==1, ...
    'Expected exactly one May survey.');

Lkm = sum(double(subR.ValidTransect_km));

assert(isfinite(Lkm) && Lkm>0, ...
    'Invalid transect length.');

%% 10. Keep original regional W/H support

FYIwh = WH(ice=="FYI");
SYIwh = WH(ice=="SYI");

FYIrange = [min(FYIwh),max(FYIwh)];
SYIrange = [min(SYIwh),max(SYIwh)];

cScan = double(C.ScanIndex);
cWH = double(C.WHMin);
cH = double(C.Height_m);

cIce = upper(strtrim(string(C.IceType)));

qc = logical(C.QCPass) & ...
    isfinite(cWH) & cWH>0 & ...
    isfinite(cH) & cH>=0.6 & ...
    cScan==sid;

supportedFYI = qc & cIce=="FYI" & ...
    cWH>=FYIrange(1) & cWH<=FYIrange(2);

supportedSYI = qc & cIce=="SYI" & ...
    cWH>=SYIrange(1) & cWH<=SYIrange(2);

regionalWH = [ ...
    cWH(supportedFYI); ...
    cWH(supportedSYI)];

nFYI = nnz(supportedFYI);
nSYI = nnz(supportedSYI);
nSupported = nFYI+nSYI;

assert(nSupported>0,'No supported regional crossings.');

fprintf('\n');
fprintf('============================================\n');
fprintf('MAY REGIONAL POPULATION\n');
fprintf('============================================\n');

fprintf('FYI crossings: %d\n',nFYI);
fprintf('SYI crossings: %d\n',nSYI);
fprintf('Total supported: %d\n',nSupported);
fprintf('Valid transect: %.2f km\n',Lkm);

clear C cScan cWH cH cIce qc ...
    supportedFYI supportedSYI

%% 11. Predict May accumulation under each scenario

regionalSeason = days(targetDate-seasonStart)/100;

Xregional = [ ...
    ones(nSupported,1), ...
    regionalSeason*ones(nSupported,1), ...
    regionalWH(:)];

coverage = 0.030*nSupported/Lkm;

mayMean = nan(nCases,1);
mayEquivalent = nan(nCases,1);
mayFYI = nan(nCases,1);
maySYI = nan(nCases,1);

for s = 1:nCases

    p = max(Xregional*beta(:,s),0);

    mayMean(s) = mean(p);

    mayFYI(s) = mean(p(1:nFYI));
    maySYI(s) = mean(p(nFYI+1:end));

    mayEquivalent(s) = coverage*mayMean(s);

end

%% 12. Validate original May regional result

assert(abs(mayMean(1)-18.6580)<0.25, ...
    ['Original regional May estimate not reproduced. ' ...
     'Check crossing selection and support.']);

fprintf('\n');
fprintf('============================================\n');
fprintf('MAY REGIONAL SENSITIVITY\n');
fprintf('============================================\n');

fprintf('Nominal coverage: %.3f%%\n',100*coverage);

fprintf('\n');
fprintf('%-34s %10s %10s %10s\n', ...
    'Scenario','Mean cm','Delta cm','Equiv cm');

for s = 1:nCases

    fprintf('%-34s %10.3f %+10.3f %10.3f\n', ...
        names{s},mayMean(s), ...
        mayMean(s)-mayMean(1), ...
        mayEquivalent(s));

end

fprintf('\n');
fprintf('FYI / SYI REGIONAL PREDICTIONS\n');

fprintf('%-34s %10s %10s\n', ...
    'Scenario','FYI cm','SYI cm');

for s = 1:nCases

    fprintf('%-34s %10.3f %10.3f\n', ...
        names{s},mayFYI(s),maySYI(s));

end

%% 13. Relative changes

fprintf('\n');
fprintf('============================================\n');
fprintf('RELATIVE CHANGES FROM ORIGINAL\n');
fprintf('============================================\n');

for s = 2:nCases

    delta = 100*(mayMean(s)/mayMean(1)-1);

    fprintf('%-34s %+8.2f%%\n',names{s},delta);

end

fprintf('\nINTERPRETATION\n');
fprintf('============================================\n');

fprintf(['Fixed-density scenarios isolate uncertainty ' ...
    'in the hydrostatic conversion factor.\n']);

fprintf(['Partial/no compensation scenarios test the ' ...
    'importance of assuming a floating response.\n']);

fprintf(['These scenarios are not empirical uncertainty ' ...
    'bounds for sinking or snow accumulation.\n']);

fprintf(['The original regional W/H support and nominal ' ...
    'coverage are identical for every scenario.\n']);

fprintf('\nDiagnostic complete. No files saved.\n');
