% =========================================================
% IS2 - ICESat-2 ATL20 v5 TOTAL FREEBOARD ALONG MOSAiC DRIFT
%
% Daily Arctic ATL20-01 observations, 25-km grid
%
% Spatial radii: 75, 100, 125 km
% Selected radius: 100 km
%
% Processing:
% - MOSAiC position at 12:00 each day
% - Equal-weighted mean of valid ATL20 grid cells
% - Preserve raw daily observations
% - Require >=3 valid cells for supported observations
% - Gaussian smoothing within +/-7 days
% - Gaussian sigma: 3.5 days
% - Require >=5 supported days for smoothing
% - Do not smooth across long observation gaps
%
% Outputs:
% - CSV and MAT containing all radii and diagnostics
% - Processed freeboard time series for Figure 2
%
% Plotting is handled separately by b09_Fig1_forcing.m.
%
% Input directories remain read-only.
% =========================================================

% =========================================================
% SETTINGS
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));

is2Dir = fullfile(projectDir,'data','IS2');
outputDir = fullfile(projectDir,'processed','IS2');

gpsFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_NSIDCback_P158_I3_20190801_20200531.csv');

radiiKm = [75 100 125];
selectedRadius = 100;

minCells = 3;
minSegments = 1;

% Gaussian smoothing
smoothHalfWindow = 7;
smoothSigmaDays = 3.5;
minSmoothDays = 5;

% Maximum distance from a smoothed date to an
% actual supported observation, in days.
maxDistanceToObservation = 4;

dateStart = datetime(2019,8,1);
dateEnd = datetime(2020,5,31);

% =========================================================
% LOAD MOSAiC TRAJECTORY
% =========================================================

if ~isfile(gpsFile)
    error('MOSAiC trajectory file not found: %s',gpsFile);
end

T = readtable(gpsFile,'VariableNamingRule','preserve');

trackTime = T.datetime;

if ~isdatetime(trackTime)
    trackTime = datetime(trackTime);
end

if ~isempty(trackTime.TimeZone)
    trackTime.TimeZone = '';
end

trackTime = trackTime(:);
trackLat = double(T.latitude(:));
trackLon = double(T.longitude(:));

validTrack = ~isnat(trackTime) & ...
    isfinite(trackLat) & ...
    isfinite(trackLon);

trackTime = trackTime(validTrack);
trackLat = trackLat(validTrack);
trackLon = trackLon(validTrack);

[trackTime,idx] = sort(trackTime);
trackLat = trackLat(idx);
trackLon = trackLon(idx);

[trackTime,ia] = unique(trackTime);
trackLat = trackLat(ia);
trackLon = trackLon(ia);

if numel(trackTime)<2
    error('Insufficient valid MOSAiC trajectory positions.');
end

% Unwrap longitude to avoid discontinuities at 180 degrees.
trackLonUnwrapped = ...
    rad2deg(unwrap(deg2rad(trackLon)));

fprintf('\nMOSAiC positions: %d\n',numel(trackTime));

% =========================================================
% DAILY ARRAYS
% =========================================================

dates = (dateStart:days(1):dateEnd)';

nDays = numel(dates);
nRadii = numel(radiiKm);

% Raw equal-cell-weighted total freeboard
FB = nan(nDays,nRadii);

% Diagnostic: weighted by segment length
FB_lengthWeighted = nan(nDays,nRadii);

% Observation support
Ncells = zeros(nDays,nRadii);
Nsegments = zeros(nDays,nRadii);
SegmentLength = zeros(nDays,nRadii);

% Daily MOSAiC positions
sampleLat = nan(nDays,1);
sampleLon = nan(nDays,1);

% =========================================================
% FIND ATL20 ARCTIC FILES
% =========================================================

files = dir(fullfile(is2Dir,'ATL20-01_*.h5'));

if isempty(files)
    error('No Arctic ATL20 HDF5 files found in %s',is2Dir);
end

[~,idx] = sort({files.name});
files = files(idx);

fprintf('ATL20 files found: %d\n',numel(files));

% =========================================================
% PROCESS DAILY ATL20 FREEBOARD
% =========================================================

for k = 1:numel(files)

    fname = fullfile(files(k).folder,files(k).name);

    token = regexp(files(k).name, ...
        '_(\d{8})\d{6}_','tokens','once');

    if isempty(token)
        fprintf('Skipping unrecognized file: %s\n',files(k).name);
        continue
    end

    monthStart = datetime(token{1}, ...
        'InputFormat','yyyyMMdd');

    % Skip files outside the requested period.
    if monthStart>dateEnd || ...
       monthStart+calmonths(1)<=dateStart
        continue
    end

    fprintf('Processing %s\n', ...
        datestr(monthStart,'mmm yyyy'));

    % -----------------------------------------------------
    % READ EACH FILE'S OWN GRID
    % -----------------------------------------------------

    gridLat = double(h5read(fname,'/grid_lat'));
    gridLon = double(h5read(fname,'/grid_lon'));

    gridLat = gridLat(:);
    gridLon = gridLon(:);

    if numel(gridLat)~=numel(gridLon)
        error('Grid coordinate mismatch in %s', ...
            files(k).name);
    end

    nMonthDays = eomday(year(monthStart),month(monthStart));

    for d = 1:nMonthDays

        currentDate = monthStart+days(d-1);

        if currentDate<dateStart || currentDate>dateEnd
            continue
        end

        row = round(days(currentDate-dateStart))+1;

        % -------------------------------------------------
        % MOSAiC POSITION AT 12:00
        % -------------------------------------------------

        sampleTime = currentDate+hours(12);

        if sampleTime<trackTime(1) || ...
           sampleTime>trackTime(end)
            continue
        end

        lat0 = interp1(trackTime,trackLat, ...
            sampleTime,'linear');

        lon0 = interp1(trackTime,trackLonUnwrapped, ...
            sampleTime,'linear');

        lon0 = mod(lon0+180,360)-180;

        if ~isfinite(lat0) || ~isfinite(lon0)
            continue
        end

        sampleLat(row) = lat0;
        sampleLon(row) = lon0;

        % -------------------------------------------------
        % DISTANCE TO EACH ATL20 GRID CELL
        % -------------------------------------------------

        dlat = deg2rad(gridLat-lat0);
        dlon = deg2rad(gridLon-lon0);

        aa = sin(dlat/2).^2 + ...
            cosd(lat0).*cosd(gridLat).*sin(dlon/2).^2;

        aa = min(1,max(0,aa));

        distanceKm = 6371*2*asin(sqrt(aa));

        % -------------------------------------------------
        % READ DAILY FREEBOARD AND DATA SUPPORT
        % -------------------------------------------------

        group = sprintf('/daily/day%02d',d);

        try
            fb = double(h5read(fname, ...
                [group '/mean_fb']));

            nseg = double(h5read(fname, ...
                [group '/n_segs']));

            segLength = double(h5read(fname, ...
                [group '/length_sum']));

        catch ME
            fprintf('Missing data %s day %02d: %s\n', ...
                datestr(monthStart,'mmm yyyy'), ...
                d,ME.message);
            continue
        end

        fb = fb(:);
        nseg = nseg(:);
        segLength = segLength(:);

        % -------------------------------------------------
        % CHECK DIMENSIONS
        % -------------------------------------------------

        if numel(fb)~=numel(gridLat) || ...
           numel(nseg)~=numel(gridLat) || ...
           numel(segLength)~=numel(gridLat)

            error(['ATL20 grid mismatch in %s day %d: ', ...
                'grid=%d, fb=%d, nseg=%d, length=%d'], ...
                files(k).name,d, ...
                numel(gridLat),numel(fb), ...
                numel(nseg),numel(segLength));
        end

        % -------------------------------------------------
        % VALID DATA MASK
        % -------------------------------------------------

        % Exclude HDF5 fill values and invalid support.
        % Do not reject physically valid negative freeboard.
        validFB = ...
            isfinite(fb) & ...
            abs(fb)<10 & ...
            isfinite(nseg) & ...
            nseg>=minSegments & ...
            nseg<1e9 & ...
            isfinite(segLength) & ...
            segLength>0 & ...
            segLength<1e12 & ...
            isfinite(gridLat) & ...
            isfinite(gridLon);

        % -------------------------------------------------
        % SPATIAL MEANS FOR EACH RADIUS
        % -------------------------------------------------

        for r = 1:nRadii

            use = validFB & ...
                distanceKm<=radiiKm(r);

            if ~any(use)
                continue
            end

            values = fb(use);
            weights = segLength(use);

            % Primary estimator: equal grid-cell weighting
            FB(row,r) = mean(values);

            % Alternative: segment-length weighting
            FB_lengthWeighted(row,r) = ...
                sum(weights.*values)/sum(weights);

            % Record support
            Ncells(row,r) = nnz(use);
            Nsegments(row,r) = sum(nseg(use));
            SegmentLength(row,r) = sum(weights);

        end
    end
end

% =========================================================
% SUPPORTED DAILY SERIES
% =========================================================

% Preserve the raw daily observations.
% Exclude poorly sampled days only from the
% supported and smoothed series.

SupportedFB = FB;
SupportedFB(Ncells<minCells) = NaN;

% =========================================================
% GAUSSIAN TEMPORAL SMOOTHING
% =========================================================

SmoothFB = nan(nDays,nRadii);
SmoothNdays = zeros(nDays,nRadii);

for r = 1:nRadii

    observedDays = find(isfinite(SupportedFB(:,r)));

    for i = 1:nDays

        if isempty(observedDays)
            continue
        end

        offsets = observedDays-i;

        inside = abs(offsets)<=smoothHalfWindow;

        selected = observedDays(inside);
        dt = offsets(inside);

        if numel(selected)<minSmoothDays
            continue
        end

        % Do not fill unsupported long gaps.
        if min(abs(dt))>maxDistanceToObservation
            continue
        end

        weights = exp(-0.5*(dt/smoothSigmaDays).^2);

        weights = weights/sum(weights);

        values = SupportedFB(selected,r);

        SmoothFB(i,r) = sum(weights.*values);
        SmoothNdays(i,r) = numel(selected);

    end
end

% =========================================================
% PRINT SUMMARY
% =========================================================

fprintf('\n============================================\n');
fprintf('ATL20 MOSAiC DAILY FREEBOARD\n');
fprintf('============================================\n');

for r = 1:nRadii

    rawValid = isfinite(FB(:,r));
    supportedValid = isfinite(SupportedFB(:,r));
    smoothValid = isfinite(SmoothFB(:,r));

    fprintf('\nRadius: %d km\n',radiiKm(r));

    fprintf('Raw days:             %d / %d\n', ...
        nnz(rawValid),nDays);

    fprintf('Days with >=%d cells: %d\n', ...
        minCells,nnz(supportedValid));

    fprintf('Smoothed days:        %d\n', ...
        nnz(smoothValid));

    if any(rawValid)

        fprintf('Mean freeboard:       %.3f m\n', ...
            mean(FB(rawValid,r)));

        fprintf('Median valid cells:   %.1f\n', ...
            median(Ncells(rawValid,r)));

        fprintf('Mean segments/day:    %.0f\n', ...
            mean(Nsegments(rawValid,r)));

        fprintf('Single-cell days:     %d\n', ...
            nnz(rawValid & Ncells(:,r)==1));

    end

    paired = isfinite(FB(:,r)) & ...
        isfinite(FB_lengthWeighted(:,r));

    if any(paired)

        fprintf('Mean weighting difference: %.3f m\n', ...
            mean(FB_lengthWeighted(paired,r)-FB(paired,r)));

    end
end

% =========================================================
% Diagnostic ICESat-2 figures omitted.

% EXPORT DAILY TIME SERIES
% =========================================================

if ~exist(outputDir,'dir')
    mkdir(outputDir);
end

Result = table(dates,sampleLat,sampleLon, ...
    'VariableNames',{'Date','Latitude','Longitude'});

for r = 1:nRadii

    suffix = sprintf('%dkm',radiiKm(r));

    Result.(sprintf('RawFB_%s_m',suffix)) = ...
        FB(:,r);

    Result.(sprintf('SupportedFB_%s_m',suffix)) = ...
        SupportedFB(:,r);

    Result.(sprintf('SmoothedFB_%s_m',suffix)) = ...
        SmoothFB(:,r);

    Result.(sprintf('LengthWeightedFB_%s_m',suffix)) = ...
        FB_lengthWeighted(:,r);

    Result.(sprintf('Ncells_%s',suffix)) = ...
        Ncells(:,r);

    Result.(sprintf('Nsegments_%s',suffix)) = ...
        Nsegments(:,r);

    Result.(sprintf('SegmentLength_%s',suffix)) = ...
        SegmentLength(:,r);

    Result.(sprintf('SmoothNdays_%s',suffix)) = ...
        SmoothNdays(:,r);

end

% =========================================================
% EXPORT CSV AND MAT
% =========================================================

csvFile = fullfile(outputDir, ...
    'ATL20_MOSAiC_daily_radius_sensitivity.csv');

matFile = fullfile(outputDir, ...
    'ATL20_MOSAiC_daily_radius_sensitivity.mat');

writetable(Result,csvFile);

save(matFile, ...
    'Result', ...
    'dates', ...
    'FB', ...
    'SupportedFB', ...
    'SmoothFB', ...
    'FB_lengthWeighted', ...
    'Ncells', ...
    'Nsegments', ...
    'SegmentLength', ...
    'SmoothNdays', ...
    'radiiKm', ...
    'selectedRadius', ...
    'minCells', ...
    'minSegments', ...
    'smoothHalfWindow', ...
    'smoothSigmaDays', ...
    'minSmoothDays', ...
    'maxDistanceToObservation');

fprintf('\n============================================\n');
fprintf('EXPORT COMPLETED\n');
fprintf('============================================\n');

fprintf('CSV: %s\n',csvFile);
fprintf('MAT: %s\n',matFile);
