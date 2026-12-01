
%% DIAGNOSTIC: REFERENCE-DURATION AND ICE-TYPE BIAS
%
% Compare seasonal date, time since ridge reference,
% and SYI indicator using ridge-balanced LORO CV.
%
% READ ONLY: no files saved, no figures generated.

clear;
clc;

%% Load the same A10 observations as previous diagnostics

projectDir = fileparts(fileparts(mfilename('fullpath')));
inputFile = fullfile(projectDir, ...
    'processed','ridge_width_corrected.mat');

assert(isfile(inputFile),'Missing %s',inputFile);

A = load(inputFile,'CorrectedObservations');
T = A.CorrectedObservations;
clear A

required = {'RidgeID','DateNum','SeasonDay', ...
    'AgeDays','WH_min','Snow30_cm','QCpass', ...
    'IceType','W_min_m','H_A35_m', ...
    'WH_A35','ScanIndex'};

assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Required fields missing.');

%% Reproduce existing QC selection

valid = logical(T.QCpass) & ...
    isfinite(T.RidgeID) & ...
    isfinite(T.DateNum) & ...
    isfinite(T.AgeDays) & ...
    isfinite(T.SeasonDay) & ...
    isfinite(T.WH_min) & T.WH_min>0 & ...
    isfinite(T.WH_A35) & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.Snow30_cm);

T = T(valid,:);

ids0 = unique(T.RidgeID);
keep = false(height(T),1);

for j = 1:numel(ids0)
    q = T.RidgeID==ids0(j);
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

%% Construct calendar time and reference duration

obsDate = datetime(double(T.DateNum(:)), ...
    'ConvertFrom','datenum');

season = double(T.SeasonDay(:))/100;
wh = double(T.WH_min(:));
snow = double(T.Snow30_cm(:));

ice = upper(strtrim(string(T.IceType(:))));
assert(all(ice=="FYI" | ice=="SYI"), ...
    'Unexpected ice type.');

syi = double(ice=="SYI");

referenceDate = NaT(n,1);
ridgeReference = NaT(nR,1);
ridgeIce = strings(nR,1);

for j = 1:nR
    q = ridge==ids(j);

    ridgeReference(j) = min(obsDate(q));
    referenceDate(q) = ridgeReference(j);
    ridgeIce(j) = ice(find(q,1,'first'));

    assert(numel(unique(ice(q)))==1, ...
        'Inconsistent ice type for ridge %d.',ids(j));
end

elapsedDays = days(obsDate-referenceDate);
elapsed = elapsedDays/100;

% Check existing recorded age before using reconstructed age.
ageRecorded = double(T.AgeDays(:));
ageDifference = elapsedDays-ageRecorded;

fprintf('\nREFERENCE-DURATION DIAGNOSTIC\n');
fprintf('========================================\n');
fprintf('Observations: %d\n',n);
fprintf('Ridges: %d\n',nR);
fprintf('Maximum difference from recorded AgeDays: %.2f days\n', ...
    max(abs(ageDifference)));

if max(abs(ageDifference))>1
    warning(['AgeDays differs from elapsed time since the ' ...
        'first QC-valid observation. Review reference dates.']);
end

%% Describe reference dates by ice type

fprintf('\nREFERENCE DATES AND DURATIONS\n');
fprintf('========================================\n');

for g = 1:2

    if g==1
        name = 'FYI';
    else
        name = 'SYI';
    end

    qR = ridgeIce==name;
    qO = ice==name;

    refDays = days(ridgeReference(qR)- ...
        datetime(2019,10,1));

    fprintf('\n%s: %d ridges, %d observations\n', ...
        name,nnz(qR),nnz(qO));

    fprintf('Median reference day since 1 Oct: %.1f\n', ...
        median(refDays));

    fprintf('Reference-day range: %.1f to %.1f\n', ...
        min(refDays),max(refDays));

    fprintf('Median elapsed time across observations: %.1f days\n', ...
        median(elapsedDays(qO)));

    fprintf('Maximum elapsed time: %.1f days\n', ...
        max(elapsedDays(qO)));
end

%% Construct regression models

names = { ...
    'M1 Season + WH', ...
    'M2 Elapsed + WH', ...
    'M3 Season + elapsed + WH', ...
    'M4 Season + elapsed + WH + SYI'};

X = { ...
    [ones(n,1),season,wh], ...
    [ones(n,1),elapsed,wh], ...
    [ones(n,1),season,elapsed,wh], ...
    [ones(n,1),season,elapsed,wh,syi]};

nModels = numel(X);

%% Ridge-balanced observation weights

weights = zeros(n,1);

for j = 1:nR
    q = ridge==ids(j);
    weights(q) = 1/(nR*nnz(q));
end

meanSnow = sum(weights.*snow);
SST = sum(weights.*(snow-meanSnow).^2);

%% Fit full models and run leave-one-ridge-out CV

cvR2 = nan(nModels,1);
cvRMSE = nan(nModels,1);
cvBias = nan(nModels,1);
groupBias = nan(nModels,2);
groupRMSE = nan(nModels,2);
fullCoefficients = cell(nModels,1);

for m = 1:nModels

    Xm = X{m};

    % Full-sample coefficients
    fullCoefficients{m} = Xm\snow;

    % Out-of-ridge predictions
    predicted = nan(n,1);

    for j = 1:nR
        test = ridge==ids(j);
        train = ~test;

        b = Xm(train,:)\snow(train);
        predicted(test) = Xm(test,:)*b;
    end

    assert(all(isfinite(predicted)), ...
        'Nonfinite CV predictions.');

    errorCV = predicted-snow;

    cvRMSE(m) = sqrt(sum(weights.*errorCV.^2));
    cvR2(m) = 1-sum(weights.*errorCV.^2)/SST;
    cvBias(m) = sum(weights.*errorCV);

    for g = 1:2

        if g==1
            q = ice=="FYI";
        else
            q = ice=="SYI";
        end

        wg = weights(q);
        wg = wg/sum(wg);

        e = errorCV(q);

        groupBias(m,g) = sum(wg.*e);
        groupRMSE(m,g) = sqrt(sum(wg.*e.^2));
    end
end

%% Overall comparison

fprintf('\nOVERALL RIDGE-BALANCED LORO PERFORMANCE\n');
fprintf('========================================\n');

fprintf('%-33s %8s %9s %9s\n', ...
    'Model','CV R2','RMSE cm','Bias cm');

for m = 1:nModels
    fprintf('%-33s %8.4f %9.3f %+9.3f\n', ...
        names{m},cvR2(m),cvRMSE(m),cvBias(m));
end

%% Class-specific performance

fprintf('\nICE-TYPE-SPECIFIC PREDICTION ERRORS\n');
fprintf('========================================\n');

fprintf(['%-33s %9s %9s %9s %9s\n'], ...
    'Model','FYI bias','SYI bias', ...
    'FYI RMSE','SYI RMSE');

for m = 1:nModels
    fprintf('%-33s %+9.2f %+9.2f %9.2f %9.2f\n', ...
        names{m}, ...
        groupBias(m,1),groupBias(m,2), ...
        groupRMSE(m,1),groupRMSE(m,2));
end

%% Coefficient information

fprintf('\nFULL-SAMPLE MODEL COEFFICIENTS\n');
fprintf('========================================\n');

for m = 1:nModels
    fprintf('\n%s\n',names{m});
    disp(fullCoefficients{m}');
end

%% Specific interpretation tests

fprintf('\nCOMPARISON WITH ORIGINAL MODEL\n');
fprintf('========================================\n');

for m = 2:nModels
    fprintf('%s\n',names{m});
    fprintf('  Delta CV R2:   %+.4f\n', ...
        cvR2(m)-cvR2(1));
    fprintf('  Delta RMSE:    %+.3f cm\n', ...
        cvRMSE(m)-cvRMSE(1));
    fprintf('  Delta SYI bias:%+.3f cm\n', ...
        groupBias(m,2)-groupBias(1,2));
end

fprintf('\nADDITIONAL SYI EFFECT AFTER TIME CORRECTION\n');
fprintf('========================================\n');

fprintf('M3 -> M4: Delta R2 = %+.4f\n', ...
    cvR2(4)-cvR2(3));

fprintf('M3 -> M4: Delta RMSE = %+.3f cm\n', ...
    cvRMSE(4)-cvRMSE(3));

fprintf('M3 -> M4: SYI coefficient = %+.3f cm\n', ...
    fullCoefficients{4}(5));

%% Baseline consistency

assert(abs(cvR2(1)-0.616973)<0.01, ...
    'Original cross-validation R2 not reproduced.');

assert(abs(cvRMSE(1)-7.6829)<0.2, ...
    'Original cross-validation RMSE not reproduced.');

fprintf('\nOriginal regression validation reproduced.\n');
fprintf('No files saved or modified.\n');
