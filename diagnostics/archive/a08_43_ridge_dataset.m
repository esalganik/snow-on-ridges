
% =========================================================
% A08 - BUILD COMBINED TRACKED-RIDGE OBSERVATION DATASET
%
% INPUT:
%   processed/ridge_statistics/R1_statistics.mat
%   ...
%   processed/ridge_statistics/R43_statistics.mat
%
% OUTPUT:
%   processed/tracked_ridge_observations.mat
%
% Creates:
%   TrackedObservations - one row per ridge and ALS scan
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

statsDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

outputFile = fullfile( ...
    projectDir,'processed', ...
    'tracked_ridge_observations.mat');

assert(isfolder(statsDir), ...
    'Reproduced A06/A07 statistics directory not found.');

% =========================================================
% SETTINGS
% =========================================================

ridgeSelection = 1:43;

seasonStart = datetime(2019,10,1);

nRidges = numel(ridgeSelection);

requiredFields = { ...
    'scan_times', ...
    'ref_idx', ...
    'final_idx', ...
    'use_for_analysis', ...
    'use_for_analysis_colocation', ...
    'local_offset_bad', ...
    'valid_scan_idx', ...
    'modal_freeboard', ...
    'local_background', ...
    'mean_crest_height', ...
    'mean_sail_width', ...
    'median_sail_width', ...
    'crest_sinking', ...
    'mean_hydro_final_sail', ...
    'ridge_predictors'};

% =========================================================
% INITIALIZE
% =========================================================

TrackedObservations = table();

ridgeSummary = zeros(nRidges,3);

fprintf('\n====================================================\n');
fprintf('A08 - COMBINED TRACKED-RIDGE OBSERVATIONS\n');
fprintf('====================================================\n');
fprintf('Ridges: %d\n',nRidges);
fprintf('Input: %s\n',statsDir);

% =========================================================
% READ EACH RIDGE
% =========================================================

for ir = 1:nRidges

    rid = ridgeSelection(ir);

    ridgeID = sprintf('R%d',rid);

    statsFile = fullfile( ...
        statsDir,[ridgeID '_statistics.mat']);

    assert(isfile(statsFile), ...
        'Missing statistics file: %s',statsFile);

    % Load only fields needed for combined observations.
    S = load(statsFile);

    assert(all(isfield(S,requiredFields)), ...
        'Required A06/A07 fields missing for %s.',ridgeID);

    % -----------------------------------------------------
    % SCAN INDICES AND DATES
    % -----------------------------------------------------

    scanTimes = S.scan_times(:);

    N = numel(scanTimes);

    assert(isdatetime(scanTimes), ...
        'scan_times must be datetime for %s.',ridgeID);

    refIdx = double(S.ref_idx);
    finalIdx = double(S.final_idx);

    assert(isscalar(refIdx) && ...
           refIdx>=1 && refIdx<=N, ...
           'Invalid reference index for %s.',ridgeID);

    assert(isscalar(finalIdx) && ...
           finalIdx>=1 && finalIdx<=N, ...
           'Invalid final index for %s.',ridgeID);

    referenceDate = scanTimes(refIdx);
    finalDate = scanTimes(finalIdx);

    assert(~isnat(referenceDate), ...
        'Reference date missing for %s.',ridgeID);

    % -----------------------------------------------------
    % QC FLAGS
    % -----------------------------------------------------

    useA04 = logical( ...
        S.use_for_analysis_colocation(:));

    useA06 = logical( ...
        S.use_for_analysis(:));

    localOffsetBad = logical( ...
        S.local_offset_bad(:));

    if isfield(S,'background_jump_bad')

        backgroundJumpBad = logical( ...
            S.background_jump_bad(:));

    else

        backgroundJumpBad = false(N,1);

    end

    assert(numel(useA04)==N && ...
           numel(useA06)==N && ...
           numel(localOffsetBad)==N && ...
           numel(backgroundJumpBad)==N, ...
           'QC flag length mismatch for %s.',ridgeID);

    expectedUse = ...
        useA04 & ...
        ~localOffsetBad & ...
        ~backgroundJumpBad;

    assert(isequal(useA06,expectedUse), ...
        'Final QC flags inconsistent for %s.',ridgeID);

    validIdx = S.valid_scan_idx(:);

    assert(isequal(find(useA06),validIdx), ...
        'valid_scan_idx mismatch for %s.',ridgeID);

    assert(useA06(refIdx) && useA06(finalIdx), ...
        'Reference/final scan excluded for %s.',ridgeID);

    % -----------------------------------------------------
    % REPRODUCED A06 MORPHOLOGY
    % -----------------------------------------------------

    modalFB = S.modal_freeboard(:);

    localFB = S.local_background(:);

    crestFB = S.mean_crest_height(:);

    widthMean = S.mean_sail_width(:);

    widthMedian = S.median_sail_width(:);

    crestSinking = S.crest_sinking(:);

    snowFinalSail = ...
        S.mean_hydro_final_sail(:);

    values = { ...
        modalFB,localFB,crestFB, ...
        widthMean,widthMedian, ...
        crestSinking,snowFinalSail};

    assert(all(cellfun(@numel,values)==N), ...
        'A06 variable length mismatch for %s.',ridgeID);

    % Crest elevation above the GLOBAL modal freeboard.
    % This is a derived convenience column, not a new
    % independent morphology estimate.

    heightModal = crestFB-modalFB;

    % Explicitly retain original A06 FWHM width definition.
    % Do not replace with modal+0.45 m width.

    WH_Modal = widthMean./heightModal;

    WH_Modal( ...
        ~isfinite(heightModal) | heightModal<=0) = NaN;

    % -----------------------------------------------------
    % A07 INITIAL PREDICTORS
    % -----------------------------------------------------

    P = S.ridge_predictors;

    predictorNames = { ...
        'initial_sail_height', ...
        'initial_sail_width_fwhm', ...
        'initial_smallscale_p95p05', ...
        'maximum_snow_accumulation'};

    assert(all(isfield(P,predictorNames)), ...
        'A07 predictors missing for %s.',ridgeID);

    initialHeight = double(P.initial_sail_height);
    initialWidth = double(P.initial_sail_width_fwhm);
    initialRoughness = ...
        double(P.initial_smallscale_p95p05);
    maximumSnow = ...
        double(P.maximum_snow_accumulation);

    assert(all(isfinite([ ...
        initialHeight,initialWidth, ...
        initialRoughness,maximumSnow])), ...
        'Nonfinite initial predictors for %s.',ridgeID);

    % -----------------------------------------------------
    % TIME VARIABLES
    % -----------------------------------------------------

    scanIndex = (1:N)';

    AgeDays = days(scanTimes-referenceDate);

    SeasonDay = days(scanTimes-seasonStart);

    % -----------------------------------------------------
    % CONSTRUCT RIDGE TABLE
    % -----------------------------------------------------

    T = table();

    T.RidgeID = repmat(rid,N,1);

    T.ScanIndex = scanIndex;

    T.Date = scanTimes;

    T.DateNum = datenum(scanTimes);

    T.ReferenceDate = repmat(referenceDate,N,1);

    T.FinalDate = repmat(finalDate,N,1);

    T.ReferenceScanIndex = repmat(refIdx,N,1);

    T.FinalScanIndex = repmat(finalIdx,N,1);

    T.AgeDays = AgeDays;

    T.SeasonDay = SeasonDay;

    % QC

    T.QC_A04 = useA04;

    T.QC_LocalOffsetBad = localOffsetBad;

    T.QC_BackgroundJumpBad = backgroundJumpBad;

    T.QCpass = useA06;

    T.IsReference = scanIndex==refIdx;

    T.IsFinal = scanIndex==finalIdx;

    % A06 observations

    T.ModalFreeboard_m = modalFB;

    T.LocalBackground_m = localFB;

    T.CrestFreeboard_m = crestFB;

    T.SailHeightModal_m = heightModal;

    T.SailWidthFWHM_m = widthMean;

    T.SailWidthMedianFWHM_m = widthMedian;

    T.WH_Modal = WH_Modal;

    T.CrestSinking_m = crestSinking;

    T.SnowFinalSail_m = snowFinalSail;

    % A07 ridge-level predictors.
    % Repeated per row to support observation-level analyses.

    T.InitialSailHeight_m = ...
        repmat(initialHeight,N,1);

    T.InitialSailWidthFWHM_m = ...
        repmat(initialWidth,N,1);

    T.InitialSmallscaleP95P05_m = ...
        repmat(initialRoughness,N,1);

    T.MaximumSnowFinalSail_m = ...
        repmat(maximumSnow,N,1);

    % -----------------------------------------------------
    % APPEND
    % -----------------------------------------------------

    TrackedObservations = [ ...
        TrackedObservations; T]; %#ok<AGROW>

    ridgeSummary(ir,:) = [ ...
        rid,N,nnz(useA06)];

    fprintf( ...
        '%-4s  scans=%2d  usable=%2d  reference=%s\n', ...
        ridgeID,N,nnz(useA06), ...
        datestr(referenceDate,'dd mmm yyyy'));

end

% =========================================================
% FINAL DATASET VALIDATION
% =========================================================

TrackedObservations = sortrows( ...
    TrackedObservations,{'RidgeID','ScanIndex'});

nAll = height(TrackedObservations);

nValid = nnz(TrackedObservations.QCpass);

nExcluded = nAll-nValid;

ids = unique(TrackedObservations.RidgeID);

assert(numel(ids)==nRidges, ...
    'Combined dataset has incorrect ridge count.');

assert(nAll==sum(ridgeSummary(:,2)), ...
    'Combined observation count mismatch.');

assert(nValid==sum(ridgeSummary(:,3)), ...
    'Combined valid observation count mismatch.');

% Ensure every ridge has exactly one reference and final scan.

for ir = 1:nRidges

    rid = ridgeSelection(ir);

    idx = TrackedObservations.RidgeID==rid;

    assert(nnz(TrackedObservations.IsReference(idx))==1, ...
        'Reference scan count incorrect for R%d.',rid);

    assert(nnz(TrackedObservations.IsFinal(idx))==1, ...
        'Final scan count incorrect for R%d.',rid);

    assert(all( ...
        TrackedObservations.QCpass( ...
        idx & TrackedObservations.IsReference)), ...
        'Reference scan fails QC for R%d.',rid);

end

% =========================================================
% VARIABLE DESCRIPTION / UNITS
% =========================================================

TrackedObservations.Properties.Description = ...
    ['Combined 43-ridge ALS observation dataset. ' ...
     'Source: reproduced A06 and A07 MATLAB outputs. ' ...
     'Includes all scans, including QC-excluded scans. ' ...
     'FWHM widths use the original A5 definition. ' ...
     'SnowFinalSail_m is hydrostatically corrected ' ...
     'accumulation within the fixed final-sail footprint.'];

% =========================================================
% SAVE
% =========================================================

outputDir = fileparts(outputFile);

if ~isfolder(outputDir)
    mkdir(outputDir);
end

save(outputFile, ...
    'TrackedObservations', ...
    'ridgeSummary', ...
    'seasonStart', ...
    '-v7.3');

% =========================================================
% REPORT
% =========================================================

fprintf('\n====================================================\n');
fprintf('A08 - FINAL SUMMARY\n');
fprintf('====================================================\n');

fprintf('Tracked ridges:         %d\n',numel(ids));
fprintf('All ridge-scan rows:    %d\n',nAll);
fprintf('QC-accepted rows:       %d\n',nValid);
fprintf('QC-excluded rows:       %d\n',nExcluded);

fprintf('\nDATASET FIELD COUNT\n');
fprintf('Variables:              %d\n', ...
    width(TrackedObservations));

fprintf('\nSaved:\n%s\n',outputFile);

fprintf('\nNo original data modified.\n');
fprintf('No figures generated.\n');

toc
