
% =========================================================
% A17 - REGIONAL SNOW ACCUMULATION UPSCALING
%
% Reproduces regional calculations from original A23.
%
% INPUTS:
%   A10: ridge_width_corrected.mat
%   A11: snow_model_results.mat
%   A14: regional_minimum_width_all_scans_
%        masked_fullscan_mode.mat
%
% MODEL:
%   Snow30_cm = b0 + b1*Season + b2*(W/H)
%   Season = days since 01-Oct-2019 / 100
%
% Reconstructs model coefficients from SAVED A11
% predictions. Does not refit observed snow data.
%
% SUPPORTED:
%   Regional W/H within tracked FYI/SYI support.
%
% BOUNDED:
%   All QC regional crossings, with W/H restricted
%   to the corresponding tracked-ice-type range.
%
% Nominal coverage:
%   f = N_crossings/L_valid(km) * 0.030 km
%
% Regional equivalent:
%   E = f * mean(Snow30_cm)
%
% IMPORTANT:
%   Coverage is a crossing-based footprint proxy,
%   NOT measured nonoverlapping ridge area.
%
% OUTPUT:
%   processed/regional/regional_snow_predictions.mat
%
% =========================================================

clear;

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

processedDir = fullfile(projectDir,'processed');

regionalDir = fullfile(processedDir,'regional');

trackedFile = fullfile( ...
    processedDir,'ridge_width_corrected.mat');

modelFile = fullfile( ...
    processedDir,'snow_model_results.mat');

regionalFile = fullfile( ...
    regionalDir, ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

outputFile = fullfile( ...
    regionalDir,'regional_snow_predictions.mat');

assert(isfile(trackedFile), ...
    'Missing A10 tracked dataset.');

assert(isfile(modelFile), ...
    'Missing A11 model results.');

assert(isfile(regionalFile), ...
    'Missing A14 regional dataset.');

% =========================================================
% SETTINGS
% =========================================================

window_m = 30;
season0 = datetime(2019,10,1);

groupNames = [ ...
    "FYI, H < 1 m"; ...
    "FYI, H >= 1 m"; ...
    "SYI"];

% Original A23 rounded coefficients used only as
% an independent consistency reference.
referenceBeta = [-15.5874; 7.7576; 2.7558];

% =========================================================
% LOAD REPRODUCED SCIENTIFIC INPUTS
% =========================================================

A = load(trackedFile,'CorrectedObservations');
T = A.CorrectedObservations;

A = load(modelFile,'Predictions','ModelResults');
P = A.Predictions;
modelBeta = A.ModelResults.CorrectedCoefficients(:);

assert(numel(modelBeta)==3 && all(isfinite(modelBeta)), ...
    'Invalid fitted coefficients in A11 model results.');
A = load(regionalFile, ...
    'CorrectedCrossings','RegionalSummary');

C = A.CorrectedCrossings;
R = A.RegionalSummary;

clear A

assert(istable(T) && istable(P) && ...
       istable(C) && istable(R), ...
    'Expected MATLAB table inputs.');

assert(height(T)==385 && height(P)==385, ...
    'Expected 385 tracked model observations.');

% =========================================================
% A11 MODEL COEFFICIENTS
%
% Previously validated against the original A40/A23 model.
%
% Pred_TimeWH_cm may contain cross-validated predictions.
% These must NOT be used to reconstruct pooled coefficients.
%
% No model fitting is performed here.
% =========================================================

fprintf('\n====================================================\n');
fprintf('A17 - REGIONAL SNOW ACCUMULATION\n');
fprintf('====================================================\n');

fprintf('Tracked observations: %d\n',height(T));

fprintf('\nOriginal validated A11 model:\n');
fprintf('Intercept: %.6f\n',modelBeta(1));
fprintf('Season:    %.6f\n',modelBeta(2));
fprintf('W/H:       %.6f\n',modelBeta(3));

fprintf('\nNo model refitting or coefficient reconstruction.\n');

% =========================================================
% TRAINING W/H SUPPORT
%
% Exactly as original A23:
% use the observed W/H ranges separately for FYI and SYI.
% =========================================================

requiredT = {'WH_min','IceType','QCpass'};

assert(all(ismember( ...
    requiredT,T.Properties.VariableNames)), ...
    'A10 tracked observations lack required fields.');

trainWH = double(T.WH_min);
trainIce = string(T.IceType);

trainQC = ...
    logical(T.QCpass) & ...
    isfinite(trainWH) & trainWH>0;

iceNames = ["FYI";"SYI"];

WHLimits = nan(2,2);

for k = 1:2

    w = trainWH( ...
        trainQC & trainIce==iceNames(k));

    assert(~isempty(w), ...
        'Missing tracked W/H for %s.',iceNames(k));

    WHLimits(k,:) = [min(w) max(w)];

end

fprintf('\nTracked W/H support:\n');

fprintf('FYI: %.3f to %.3f\n',WHLimits(1,:));
fprintf('SYI: %.3f to %.3f\n',WHLimits(2,:));

% =========================================================
% REGIONAL CROSSINGS
% =========================================================

requiredC = { ...
    'ScanIndex','IceType','WHMin', ...
    'Height_m','QCPass'};

requiredR = { ...
    'ScanIndex','Date','ValidTransect_km'};

assert(all(ismember( ...
    requiredC,C.Properties.VariableNames)), ...
    'Regional crossing variables missing.');

assert(all(ismember( ...
    requiredR,R.Properties.VariableNames)), ...
    'Regional summary variables missing.');

cScan = double(C.ScanIndex);
cIce = string(C.IceType);
cWH = double(C.WHMin);
cH = double(C.Height_m);

cQC = ...
    logical(C.QCPass) & ...
    isfinite(cWH) & cWH>0 & ...
    isfinite(cH) & cH>=0.6;

regionalDates = dateshift( ...
    datetime(R.Date),'start','day');

scanDates = sort(unique(regionalDates));

nd = numel(scanDates);
ng = 3;

assert(nd==15, ...
    'Expected 15 regional survey dates.');

% =========================================================
% INITIALIZE ORIGINAL A23 OUTPUT ARRAYS
% =========================================================

Ngrp_sup = zeros(nd,ng);
Ngrp_bound = zeros(nd,ng);

snow_sup = nan(nd,ng);
snow_bound = nan(nd,ng);

frac_sup = nan(nd,ng);
frac_bound = nan(nd,ng);

E_sup = nan(nd,ng);
E_bound = nan(nd,ng);

Ntype_sup = zeros(nd,2);
Ntype_bound = zeros(nd,2);

cover = nan(nd,2);

ValidLength_km = nan(nd,1);
ScanIndex = nan(nd,1);

% =========================================================
% REGIONAL UPSCALING
%
% Preserve the original A23 group definitions,
% W/H filtering, zero clipping, and area calculation.
% =========================================================

for i = 1:nd

    date = scanDates(i);

    sub = R(regionalDates==date,:);

    scans = unique(double(sub.ScanIndex));

    assert(numel(scans)==1, ...
        'Expected one regional scan per date.');

    sid = scans(1);
    ScanIndex(i) = sid;

    Lkm = sum(double(sub.ValidTransect_km));

    assert(isfinite(Lkm) && Lkm>0, ...
        'Invalid regional transect length.');

    ValidLength_km(i) = Lkm;

    season = days(date-season0)/100;

    use = cQC & cScan==sid;

    % -----------------------------------------------------
    % FYI/SYI TRAINING SUPPORT COVERAGE
    % -----------------------------------------------------

    for typ = 1:2

        typeMask = use & cIce==iceNames(typ);

        ww = cWH(typeMask);

        lim = WHLimits(typ,:);

        if ~isempty(ww)

            cover(i,typ) = 100*mean( ...
                ww>=lim(1) & ww<=lim(2));

        end

        Ntype_sup(i,typ) = nnz( ...
            ww>=lim(1) & ww<=lim(2));

        Ntype_bound(i,typ) = numel(ww);

    end

    % -----------------------------------------------------
    % ORIGINAL THREE REGIONAL GROUPS
    %
    % FYI classes use CURRENT sail height.
    % -----------------------------------------------------

    groupMask = cell(3,1);

    groupMask{1} = ...
        use & cIce=="FYI" & cH<1.0;

    groupMask{2} = ...
        use & cIce=="FYI" & cH>=1.0;

    groupMask{3} = ...
        use & cIce=="SYI";

    for g = 1:ng

        ww = cWH(groupMask{g});

        if g<=2

            lim = WHLimits(1,:);

        else

            lim = WHLimits(2,:);

        end

        % ---------------------------------------------
        % SUPPORTED: discard out-of-domain crossings
        % ---------------------------------------------

        inside = ...
            ww>=lim(1) & ww<=lim(2);

        ww_sup = ww(inside);

        % ---------------------------------------------
        % BOUNDED: keep all crossings, limit predictor
        % ---------------------------------------------

        ww_bnd = min(max( ...
            ww,lim(1)),lim(2));

        Ngrp_sup(i,g) = numel(ww_sup);
        Ngrp_bound(i,g) = numel(ww_bnd);

        % Nominal window coverage, not unique ridge area.

        frac_sup(i,g) = ...
            Ngrp_sup(i,g)/Lkm*(window_m/1000);

        frac_bound(i,g) = ...
            Ngrp_bound(i,g)/Lkm*(window_m/1000);

        if ~isempty(ww_sup)

            snow = ...
                modelBeta(1) + ...
                modelBeta(2)*season + ...
                modelBeta(3)*ww_sup;

            % Original A23 truncates negative predictions.
            snow = max(snow,0);

            snow_sup(i,g) = mean(snow);

            E_sup(i,g) = ...
                frac_sup(i,g)*snow_sup(i,g);

        end

        if ~isempty(ww_bnd)

            snow = ...
                modelBeta(1) + ...
                modelBeta(2)*season + ...
                modelBeta(3)*ww_bnd;

            snow = max(snow,0);

            snow_bound(i,g) = mean(snow);

            E_bound(i,g) = ...
                frac_bound(i,g)*snow_bound(i,g);

        end

    end

    % -----------------------------------------------------
    % CHECK REGIONAL POPULATION CONSISTENCY
    % -----------------------------------------------------

    assert(sum(Ngrp_bound(i,:))==nnz(use), ...
        'Regional group population mismatch.');

    assert(sum(Ntype_sup(i,:))==sum(Ngrp_sup(i,:)), ...
        'Supported FYI/SYI population mismatch.');

end

% =========================================================
% REGIONAL TOTALS
% =========================================================

frac_tot_sup = sum(frac_sup,2,'omitnan');

frac_tot_bound = sum(frac_bound,2,'omitnan');

E_tot_sup = sum(E_sup,2,'omitnan');

E_tot_bound = sum(E_bound,2,'omitnan');

snow_mean_all_sup = ...
    E_tot_sup./max(frac_tot_sup,eps);

snow_mean_all_bound = ...
    E_tot_bound./max(frac_tot_bound,eps);

% =========================================================
% CREATE REUSABLE SURVEY SUMMARY
% =========================================================

RegionalSnowSummary = table( ...
    scanDates, ...
    ScanIndex, ...
    ValidLength_km, ...
    snow_mean_all_sup, ...
    frac_tot_sup, ...
    E_tot_sup, ...
    snow_mean_all_bound, ...
    frac_tot_bound, ...
    E_tot_bound, ...
    Ntype_sup(:,1), ...
    Ntype_sup(:,2), ...
    cover(:,1), ...
    cover(:,2), ...
    'VariableNames',{ ...
    'Date', ...
    'ScanIndex', ...
    'ValidLength_km', ...
    'SupportedSnow_cm', ...
    'SupportedFraction', ...
    'SupportedEquivalent_cm', ...
    'BoundedSnow_cm', ...
    'BoundedFraction', ...
    'BoundedEquivalent_cm', ...
    'SupportedFYICrossings', ...
    'SupportedSYICrossings', ...
    'FYIWithinSupport_pct', ...
    'SYIWithinSupport_pct'});

% =========================================================
% SAVE SETTINGS
% =========================================================

Settings = struct();

Settings.Description = ...
    'Regional ridge-associated snow accumulation';

Settings.SourceMethod = ...
    'Original regional A23 supported/bounded calculation';

Settings.Window_m = window_m;
Settings.SeasonReference = season0;

Settings.ModelCoefficients = modelBeta;
Settings.ModelSourceFile = modelFile;

Settings.TrackedInput = trackedFile;
Settings.RegionalInput = regionalFile;

Settings.IceTypes = iceNames;
Settings.GroupNames = groupNames;

Settings.TrainingWHLimits = WHLimits;

Settings.CoverageDefinition = ...
    ['Number of accepted ridge crossings divided by ' ...
     'valid sampled transect length, times 30 m. ' ...
     'This is a nominal footprint proxy, not union area.'];

Settings.SnowDefinition = ...
    ['Additional 30-m ridge-window snow accumulation ' ...
     'relative to the tracked ridge reference state, ' ...
     'not total snow depth.'];

% =========================================================
% CONSOLE SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('A17 - REGIONAL SNOW PREDICTION SUMMARY\n');
fprintf('====================================================\n');

fprintf('\nPRIMARY: SUPPORTED CROSSINGS\n');

fprintf('%-12s %10s %10s %10s %10s\n', ...
    'Date','Snow cm','Area %','Eq. cm','FYI/SYI');

for i = 1:nd

    fprintf('%-12s %10.2f %10.1f %10.2f %d/%d\n', ...
        datestr(scanDates(i),'yyyy-mm-dd'), ...
        snow_mean_all_sup(i), ...
        100*frac_tot_sup(i), ...
        E_tot_sup(i), ...
        Ntype_sup(i,1), ...
        Ntype_sup(i,2));

end

fprintf('\nMAY 2020 SUPPORTED ESTIMATES\n');

fprintf('Mean ridge-window snow:       %.2f cm\n', ...
    snow_mean_all_sup(end));

fprintf('Nominal 30 m coverage:        %.1f %%\n', ...
    100*frac_tot_sup(end));

fprintf('Regional equivalent:          %.2f cm\n', ...
    E_tot_sup(end));

fprintf('\nMAY 2020 BOUNDED SENSITIVITY\n');

fprintf('Mean ridge-window snow:       %.2f cm\n', ...
    snow_mean_all_bound(end));

fprintf('Nominal 30 m coverage:        %.1f %%\n', ...
    100*frac_tot_bound(end));

fprintf('Regional equivalent:          %.2f cm\n', ...
    E_tot_bound(end));

% =========================================================
% SAVE REPRODUCED REGIONAL PREDICTIONS
% =========================================================

save(outputFile, ...
    'RegionalSnowSummary', ...
    'scanDates', ...
    'groupNames', ...
    'WHLimits', ...
    'modelBeta', ...
    'Ngrp_sup', ...
    'Ngrp_bound', ...
    'snow_sup', ...
    'snow_bound', ...
    'frac_sup', ...
    'frac_bound', ...
    'E_sup', ...
    'E_bound', ...
    'Ntype_sup', ...
    'Ntype_bound', ...
    'cover', ...
    'frac_tot_sup', ...
    'frac_tot_bound', ...
    'E_tot_sup', ...
    'E_tot_bound', ...
    'snow_mean_all_sup', ...
    'snow_mean_all_bound', ...
    'Settings', ...
    '-v7.3');

fprintf('\nSaved regional predictions:\n%s\n', ...
    outputFile);

fprintf('\nNo models refitted.\n');
fprintf('No original scientific datasets modified.\n');

fprintf('\nA17 completed successfully.\n');
