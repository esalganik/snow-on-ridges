
% =========================================================
% A09 - REPRODUCE A35 SNOW RESPONSE AND OBSERVATION SELECTION
%
% Reproduces the original A40/A35 baseline dataset:
%   - original valid scans and reference-age QC
%   - sail height above global modal freeboard
%   - sail width at modal freeboard + 0.45 m
%   - mean snow accumulation within crest +/-15 m
%   - minimum 50% valid sail-width sections
%   - minimum 2 observations per ridge
%
% SCIENTIFIC INPUT:
%   processed/ridge_statistics/R*_statistics.mat
%
% OUTPUT:
%   processed/ridge_snow_30m.mat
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
    projectDir,'processed','ridge_snow_30m.mat');

assert(isfolder(statsDir), ...
    'Reproduced ridge statistics directory missing.');

% =========================================================
% ORIGINAL A35/A40 SETTINGS
% =========================================================

ridgeSelection = 1:43;

seasonStart = datetime(2019,10,1);

snowHalfWindow = 15;
widthOffset = 0.45;
minValidFraction = 0.50;
minObservationsPerRidge = 2;

% =========================================================
% INITIALIZE OUTPUT
% =========================================================

records = zeros(0,10);

fprintf('\n====================================================\n');
fprintf('A09 - REPRODUCE 30 M SNOW ACCUMULATION\n');
fprintf('====================================================\n');

fprintf('Ridges: %d\n',numel(ridgeSelection));
fprintf('Snow window: +/- %.1f m\n',snowHalfWindow);
fprintf('Width threshold: modal + %.2f m\n',widthOffset);

% =========================================================
% PROCESS ALL RIDGES
% =========================================================

for rid = ridgeSelection

    ridgeID = sprintf('R%d',rid);

    f = fullfile( ...
        statsDir,[ridgeID '_statistics.mat']);

    assert(isfile(f), ...
        'Missing reproduced ridge statistics: %s',f);

    S = load(f, ...
        'centered_profiles', ...
        'hydro_profile', ...
        'scan_times', ...
        'valid_scan_idx', ...
        'ref_idx', ...
        'modal_freeboard', ...
        'profile_limits', ...
        'crest_height');

    required = { ...
        'centered_profiles', ...
        'hydro_profile', ...
        'scan_times', ...
        'valid_scan_idx', ...
        'ref_idx', ...
        'modal_freeboard', ...
        'profile_limits', ...
        'crest_height'};

    assert(all(isfield(S,required)), ...
        'Missing required A06 fields for R%d.',rid);

    refIdx = S.ref_idx;

    assert(isscalar(refIdx) && ...
        isfinite(refIdx) && ...
        refIdx>=1 && ...
        refIdx<=numel(S.scan_times), ...
        'Invalid reference index for R%d.',rid);

    referenceDate = S.scan_times(refIdx);

    assert(~isnat(referenceDate), ...
        'Invalid reference date for R%d.',rid);

    % Original A40 classification:
    % first scan = SYI; later first observation = FYI.

    iceCode = 1;

    if refIdx == 1
        iceCode = 2;
    end

    % -----------------------------------------------------
    % ORIGINAL A35 SCAN SELECTION
    % -----------------------------------------------------

    scans = unique(S.valid_scan_idx(:));

    scans = scans( ...
        isfinite(scans) & ...
        scans==floor(scans) & ...
        scans>=1 & ...
        scans<=numel(S.centered_profiles) & ...
        scans<=size(S.hydro_profile,1) & ...
        scans<=numel(S.scan_times) & ...
        scans<=numel(S.modal_freeboard) & ...
        scans<=size(S.crest_height,2));

    countBefore = size(records,1);

    for k = scans'

        if isnat(S.scan_times(k))
            continue
        end

        ageDays = days( ...
            S.scan_times(k)-referenceDate);

        if ~isfinite(ageDays) || ...
           ageDays<0 || ...
           ~isfinite(S.modal_freeboard(k))

            continue
        end

        seasonDay = days( ...
            S.scan_times(k)-seasonStart);

        if ~isfinite(seasonDay)
            continue
        end

        P = double(S.centered_profiles{k});

        if isempty(P) || size(P,2)<2
            continue
        end

        % -------------------------------------------------
        % A35 SAIL HEIGHT
        % -------------------------------------------------

        hh = double(S.crest_height(:,k)) - ...
            double(S.modal_freeboard(k));

        hh = hh(isfinite(hh) & hh>0);

        if numel(hh)<2
            continue
        end

        H_A35 = mean(hh);

        % -------------------------------------------------
        % A35 WIDTH AT MODAL FREEBOARD + 0.45 M
        % -------------------------------------------------

        xprof = linspace( ...
            S.profile_limits(1), ...
            S.profile_limits(2), ...
            size(P,2));

        [~,ic] = min(abs(xprof));

        level = ...
            double(S.modal_freeboard(k)) + ...
            widthOffset;

        [W_A35,validFraction] = ...
            original_width_A35( ...
            P,xprof,ic,level);

        if ~isfinite(W_A35) || ...
           W_A35<=0 || ...
           validFraction<minValidFraction

            continue
        end

        WH_A35 = W_A35/H_A35;

        if ~isfinite(WH_A35)
            continue
        end

        % -------------------------------------------------
        % ORIGINAL SNOW RESPONSE:
        % TRAPEZOIDAL INTEGRATION OVER +/-15 M
        % -------------------------------------------------

        snowProfile = ...
            double(S.hydro_profile(k,:));

        xs = linspace( ...
            S.profile_limits(1), ...
            S.profile_limits(2), ...
            numel(snowProfile));

        inside = abs(xs)<=snowHalfWindow;

        if nnz(inside)<2 || ...
           any(~isfinite(snowProfile(inside)))

            continue
        end

        Snow30_cm = ...
            100*trapz( ...
            xs(inside), ...
            snowProfile(inside)) / ...
            (2*snowHalfWindow);

        if ~isfinite(Snow30_cm)
            continue
        end

        dateNum = datenum( ...
            dateshift( ...
            S.scan_times(k),'start','day'));

        % -------------------------------------------------
        % APPEND ORIGINAL A35 OBSERVATION VARIABLES
        % -------------------------------------------------

        records(end+1,:) = [ ...
            rid, ...
            k, ...
            dateNum, ...
            ageDays, ...
            seasonDay, ...
            W_A35, ...
            H_A35, ...
            WH_A35, ...
            Snow30_cm, ...
            iceCode]; %#ok<AGROW>

    end

    fprintf( ...
        'R%-3d  A35 observations: %2d\n', ...
        rid,size(records,1)-countBefore);

end

assert(~isempty(records), ...
    'No A35 observations were generated.');

% =========================================================
% ORIGINAL MINIMUM 2 OBSERVATIONS PER RIDGE
% =========================================================

ids = unique(records(:,1));

keep = false(size(records,1),1);

for j = 1:numel(ids)

    rr = records(:,1)==ids(j);

    if nnz(rr)>=minObservationsPerRidge
        keep(rr) = true;
    end

end

records = records(keep,:);

% =========================================================
% BUILD OUTPUT TABLE
% =========================================================

SnowObservations = array2table( ...
    records, ...
    'VariableNames',{ ...
    'RidgeID', ...
    'ScanIndex', ...
    'DateNum', ...
    'AgeDays', ...
    'SeasonDay', ...
    'W_A35_m', ...
    'H_A35_m', ...
    'WH_A35', ...
    'Snow30_cm', ...
    'IceCode'});

SnowObservations.Date = datetime( ...
    SnowObservations.DateNum, ...
    'ConvertFrom','datenum');

SnowObservations.IceType = ...
    repmat("FYI",height(SnowObservations),1);

SnowObservations.IceType( ...
    SnowObservations.IceCode==2) = "SYI";

SnowObservations = sortrows( ...
    SnowObservations,{'RidgeID','ScanIndex'});

% Original-file validation is not part of the independent processing.

% =========================================================
% METADATA
% =========================================================

Settings = struct();

Settings.snowHalfWindow_m = snowHalfWindow;
Settings.widthOffset_m = widthOffset;
Settings.minValidFraction = minValidFraction;
Settings.minObservationsPerRidge = ...
    minObservationsPerRidge;
Settings.seasonStart = seasonStart;

Settings.source = ...
    'Reproduced A06 ridge statistics';

Settings.originalMethod = ...
    'A35 selection and A40 baseline observations';

Diagnostics = struct();

Diagnostics.Nridges = numel( ...
    unique(SnowObservations.RidgeID));

Diagnostics.Nobservations = ...
    height(SnowObservations);

Diagnostics.NFYI = numel(unique( ...
    SnowObservations.RidgeID( ...
    SnowObservations.IceCode==1)));

Diagnostics.NSYI = numel(unique( ...
    SnowObservations.RidgeID( ...
    SnowObservations.IceCode==2)));

Diagnostics.OriginalComparisonPerformed = false;

% =========================================================
% SAVE TO REPRODUCIBILITY PROJECT ONLY
% =========================================================

outDir = fileparts(outputFile);

if ~isfolder(outDir)
    mkdir(outDir);
end

save(outputFile, ...
    'SnowObservations', ...
    'Settings', ...
    'Diagnostics');

% =========================================================
% FINAL REPORT
% =========================================================

fprintf('\n====================================================\n');
fprintf('A09 - FINAL SUMMARY\n');
fprintf('====================================================\n');

fprintf('Ridges:       %d\n',Diagnostics.Nridges);
fprintf('Observations: %d\n',Diagnostics.Nobservations);
fprintf('FYI ridges:   %d\n',Diagnostics.NFYI);
fprintf('SYI ridges:   %d\n',Diagnostics.NSYI);

fprintf('Original comparison: Not performed\n');

fprintf('\nSaved:\n%s\n',outputFile);

fprintf('\nOriginal project unchanged.\n');

toc

% =========================================================
% LOCAL FUNCTION: EXACT ORIGINAL A35 WIDTH CALCULATION
% =========================================================

function [W,vf] = original_width_A35(P,x,ic,level)

    ns = size(P,1);
    np = size(P,2);

    L = nan(ns,1);
    R = nan(ns,1);

    for j = 1:ns

        p = P(j,:);

        if ~isfinite(p(ic)) || p(ic)<=level
            continue
        end

        il = ic;
        ir = ic;

        while il>1 && ...
              isfinite(p(il-1)) && ...
              p(il-1)>level

            il = il-1;

        end

        while ir<np && ...
              isfinite(p(ir+1)) && ...
              p(ir+1)>level

            ir = ir+1;

        end

        if il>1 && ...
           isfinite(p(il-1)) && ...
           p(il-1)<=level

            L(j) = x(il-1) + ...
                (level-p(il-1))* ...
                (x(il)-x(il-1))/ ...
                (p(il)-p(il-1));

        end

        if ir<np && ...
           isfinite(p(ir+1)) && ...
           p(ir+1)<=level

            R(j) = x(ir) + ...
                (level-p(ir))* ...
                (x(ir+1)-x(ir))/ ...
                (p(ir+1)-p(ir));

        end

    end

    good = isfinite(L) & ...
           isfinite(R) & ...
           R>L;

    vf = nnz(good)/ns;

    if nnz(good)<2

        W = NaN;

    else

        W = median(R(good)) - ...
            median(L(good));

    end

end
