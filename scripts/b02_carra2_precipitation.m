% =========================================================
% A8 - CARRA2 PRECIPITATION ALONG MOSAiC DRIFT
%
% August 2019 - May 2020
%
% reimportRaw = true:
%   Read original NetCDF files and extract precipitation
%   along the reconstructed MOSAiC trajectory.
%   Save interpolated time series for subsequent use.
%
% reimportRaw = false:
%   Load previously extracted precipitation.
%
% Save the processed precipitation time series for Figure 2.
% Plotting is handled separately by b09_Fig1_forcing.m.
% =========================================================

reimportRaw = true;

projectDir = fileparts(fileparts(mfilename('fullpath')));

dataDir = fullfile(projectDir,'data');

gpsFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_NSIDCback_P158_I3_20190801_20200531.csv');

ncFiles = {
    fullfile(dataDir,'carra2_prec_2019.nc')
    fullfile(dataDir,'carra2_prec_2020.nc')
};

processedDir = fullfile(projectDir,'processed');

if ~isfolder(processedDir)
    mkdir(processedDir);
end

cacheFile = fullfile(processedDir, ...
    'A8_CARRA2_MOSAiC_daily_precipitation.mat');

figFile = fullfile(projectDir,'figures', ...
    'A8_CARRA2_precipitation_MOSAiC_20190801_20200531.png');

startDate = datetime(2019,8,1,'TimeZone','UTC');
endDate = datetime(2020,5,31,'TimeZone','UTC');

fprintf('\n============================================\n');
fprintf('A8 - CARRA2 PRECIPITATION ALONG MOSAiC\n');
fprintf('============================================\n');

% =========================================================
% IMPORT RAW NETCDF OR LOAD EXTRACTED DATA
% =========================================================

if reimportRaw

    fprintf('\nMode: Reimport raw CARRA2 NetCDF\n');

    assert(isfile(gpsFile),'MOSAiC GPS file not found.');

    for f = 1:numel(ncFiles)
        assert(isfile(ncFiles{f}), ...
            'CARRA2 file not found: %s',ncFiles{f});
    end

    % -----------------------------------------------------
    % Read GPS trajectory
    % -----------------------------------------------------

    G = readtable(gpsFile,'VariableNamingRule','preserve');

    rawTime = G.datetime;

    if isdatetime(rawTime)
        gpsTime = rawTime;
        gpsTime.TimeZone = 'UTC';
    else
        gpsTime = datetime(string(rawTime),'TimeZone','UTC');
    end

    gpsLat = double(G.latitude);
    gpsLon = double(G.longitude);

    valid = ~isnat(gpsTime) & ...
        isfinite(gpsLat) & isfinite(gpsLon);

    gpsTime = gpsTime(valid);
    gpsLat = gpsLat(valid);
    gpsLon = gpsLon(valid);

    [gpsTime,order] = sort(gpsTime);

    gpsLat = gpsLat(order);
    gpsLon = gpsLon(order);

    [gpsTime,order] = unique(gpsTime,'stable');

    gpsLat = gpsLat(order);
    gpsLon = gpsLon(order);

    % -----------------------------------------------------
    % Daily positions at 09 UTC
    % -----------------------------------------------------

    allDates = (startDate:days(1):endDate)';
    sampleTime = allDates + hours(9);

    tGPS = posixtime(gpsTime);
    tSample = posixtime(sampleTime);

    floeLat = interp1(tGPS,gpsLat,tSample,'linear',NaN);

    lonUnwrapped = rad2deg(unwrap(deg2rad(gpsLon)));

    floeLon = interp1(tGPS,lonUnwrapped, ...
        tSample,'linear',NaN);

    floeLon = mod(floeLon+180,360)-180;

    assert(all(isfinite(floeLat) & isfinite(floeLon)), ...
        'Missing daily GPS positions.');

    % -----------------------------------------------------
    % Initialize extracted data
    % -----------------------------------------------------

    N = numel(allDates);

    totalMM = NaN(N,1);
    solidMM = NaN(N,1);
    nearestKm = NaN(N,1);

    % -----------------------------------------------------
    % Process both CARRA2 files
    % -----------------------------------------------------

    for f = 1:numel(ncFiles)

        ncFile = ncFiles{f};

        [~,fileName,ext] = fileparts(ncFile);

        fprintf('\nReading %s%s\n',fileName,ext);

        info = ncinfo(ncFile);
        names = string({info.Variables.Name});

        tpName = findVariable(names, ...
            ["tp","total_precipitation"]);

        spName = findVariable(names, ...
            ["titspf", ...
            "time_integral_of_total_solid_precipitation_flux"]);

        latName = findVariable(names,["latitude","lat"]);
        lonName = findVariable(names,["longitude","lon"]);

        timeName = findVariable(names,"valid_time");

        tpInfo = ncinfo(ncFile,tpName);
        spInfo = ncinfo(ncFile,spName);
        latInfo = ncinfo(ncFile,latName);

        tpUnits = string(ncreadatt(ncFile,tpName,'units'));
        spUnits = string(ncreadatt(ncFile,spName,'units'));

        timeUnits = string(ncreadatt( ...
            ncFile,timeName,'units'));

        daysNC = decodeNCTime( ...
            double(ncread(ncFile,timeName)),timeUnits);

        daysNC = dateshift(daysNC(:),'start','day');

        idxNC = find(daysNC>=startDate & ...
                     daysNC<=endDate);

        [found,idxOutput] = ismember( ...
            daysNC(idxNC),allDates);

        assert(all(found),'Unexpected NetCDF dates.');

        % -------------------------------------------------
        % Read geographic grid
        % -------------------------------------------------

        latGrid = double(ncread(ncFile,latName));
        lonGrid = double(ncread(ncFile,lonName));

        spatialDims = string({latInfo.Dimensions.Name});

        tpDims = string({tpInfo.Dimensions.Name});
        spDims = string({spInfo.Dimensions.Name});

        [okTP,posTP] = ismember(spatialDims,tpDims);
        [okSP,posSP] = ismember(spatialDims,spDims);

        assert(all(okTP) && all(okSP), ...
            'Unexpected CARRA2 grid dimensions.');

        tpTimeDim = find(tpDims=="time",1);
        spTimeDim = find(spDims=="time",1);

        % -------------------------------------------------
        % Coarse grid for fast nearest-cell search
        % -------------------------------------------------

        stride = 24;

        coarseRows = 1:stride:size(latGrid,1);
        coarseCols = 1:stride:size(latGrid,2);

        coarseLat = latGrid(coarseRows,coarseCols);
        coarseLon = lonGrid(coarseRows,coarseCols);

        phi = deg2rad(coarseLat);
        lambda = deg2rad(coarseLon);

        cx = cos(phi).*cos(lambda);
        cy = cos(phi).*sin(lambda);
        cz = sin(phi);

        % -------------------------------------------------
        % Extract daily precipitation
        % -------------------------------------------------

        for k = 1:numel(idxNC)

            n = idxNC(k);
            out = idxOutput(k);

            lat0 = deg2rad(floeLat(out));
            lon0 = deg2rad(floeLon(out));

            vx = cos(lat0)*cos(lon0);
            vy = cos(lat0)*sin(lon0);
            vz = sin(lat0);

            score = cx*vx + cy*vy + cz*vz;
            score(~isfinite(score)) = -Inf;

            [~,ii] = max(score(:));
            [ic,jc] = ind2sub(size(score),ii);

            iCenter = coarseRows(ic);
            jCenter = coarseCols(jc);

            ir = max(1,iCenter-2*stride): ...
                 min(size(latGrid,1),iCenter+2*stride);

            jr = max(1,jCenter-2*stride): ...
                 min(size(latGrid,2),jCenter+2*stride);

            phi = deg2rad(latGrid(ir,jr));
            lambda = deg2rad(lonGrid(ir,jr));

            fineScore = ...
                cos(phi).*cos(lambda)*vx + ...
                cos(phi).*sin(lambda)*vy + ...
                sin(phi)*vz;

            fineScore(~isfinite(fineScore)) = -Inf;

            [best,ii] = max(fineScore(:));
            [di,dj] = ind2sub(size(fineScore),ii);

            i = ir(di);
            j = jr(dj);

            nearestKm(out) = ...
                6371*acos(max(-1,min(1,best)));

            startsTP = ones(1,numel(tpInfo.Dimensions));
            startsSP = ones(1,numel(spInfo.Dimensions));

            startsTP(posTP) = [i,j];
            startsSP(posSP) = [i,j];

            startsTP(tpTimeDim) = n;
            startsSP(spTimeDim) = n;

            a = double(ncread(ncFile,tpName, ...
                startsTP,ones(size(startsTP))));

            b = double(ncread(ncFile,spName, ...
                startsSP,ones(size(startsSP))));

            totalMM(out) = convertToMM(a,tpUnits);
            solidMM(out) = convertToMM(b,spUnits);

        end

        fprintf('Extracted %d days, median distance %.2f km\n', ...
            numel(idxNC), ...
            median(nearestKm(idxOutput),'omitnan'));

        clear latGrid lonGrid cx cy cz

    end

    % -----------------------------------------------------
    % Handle negligible negative precipitation values
    % -----------------------------------------------------

    totalMM = max(totalMM,0);
    solidMM = max(solidMM,0);

    % -----------------------------------------------------
    % Save extracted daily series
    % -----------------------------------------------------

    save(cacheFile, ...
        'allDates','totalMM','solidMM','nearestKm', ...
        'floeLat','floeLon');

    fprintf('\nSaved extracted precipitation:\n%s\n',cacheFile);

else

    fprintf('\nMode: Load previously extracted precipitation\n');

    assert(isfile(cacheFile), ...
        ['Cached precipitation not found. ' ...
         'Run once with reimportRaw = true.']);

    load(cacheFile, ...
        'allDates','totalMM','solidMM','nearestKm', ...
        'floeLat','floeLon');

    fprintf('Loaded:\n%s\n',cacheFile);

end

% =========================================================
% MONTHLY AND SEASONAL STATISTICS
% =========================================================

cumTotal = cumsum(totalMM);
cumSolid = cumsum(solidMM);

fprintf('\n============================================\n');
fprintf('CARRA2 MOSAiC PRECIPITATION\n');
fprintf('============================================\n');

fprintf('Dates: %s to %s\n', ...
    datestr(allDates(1),'dd-mmm-yyyy'), ...
    datestr(allDates(end),'dd-mmm-yyyy'));

fprintf('Valid days: %d / %d\n', ...
    nnz(isfinite(totalMM) & isfinite(solidMM)), ...
    numel(allDates));

fprintf('Total precipitation: %.1f mm w.e.\n', ...
    sum(totalMM,'omitnan'));

fprintf('Solid precipitation: %.1f mm w.e.\n', ...
    sum(solidMM,'omitnan'));

fprintf('Solid fraction: %.1f %%\n', ...
    100*sum(solidMM,'omitnan')/sum(totalMM,'omitnan'));

fprintf('\nMONTHLY TOTALS (mm water equivalent)\n');
fprintf(' Month       Total    Solid   Solid %%\n');

for m = 1:10

    firstMonth = startDate + calmonths(m-1);

    ix = year(allDates)==year(firstMonth) & ...
         month(allDates)==month(firstMonth);

    t = sum(totalMM(ix),'omitnan');
    s = sum(solidMM(ix),'omitnan');

    fprintf(' %s    %7.1f  %7.1f   %5.1f\n', ...
        datestr(firstMonth,'mmm yyyy'), ...
        t,s,100*s/max(t,eps));

end

ixEarly = allDates < datetime(2019,10,1,'TimeZone','UTC');

fprintf('\nAUG-SEP 2019:\n');
fprintf('Total precipitation: %.1f mm w.e.\n', ...
    sum(totalMM(ixEarly),'omitnan'));
fprintf('Solid precipitation: %.1f mm w.e.\n', ...
    sum(solidMM(ixEarly),'omitnan'));

% =========================================================
% Diagnostic precipitation plot omitted.

% =========================================================
% LOCAL FUNCTIONS
% =========================================================

function var = findVariable(names,options)

    idx = find(ismember(lower(names),lower(options)),1);

    assert(~isempty(idx), ...
        'Missing NetCDF variable: %s',strjoin(options,', '));

    var = char(names(idx));
end

function time = decodeNCTime(raw,unitText)

    unitText = char(unitText);

    tokens = regexp(unitText, ...
        '^(seconds|hours|days) since (\d{4}-\d{2}-\d{2})(?:[T ](\d{2}:\d{2}:\d{2}))?', ...
        'tokens','once','ignorecase');

    assert(~isempty(tokens), ...
        'Unsupported NetCDF time units: %s',unitText);

    origin = datetime(tokens{2}, ...
        'InputFormat','yyyy-MM-dd','TimeZone','UTC');

    if numel(tokens)>=3 && ~isempty(tokens{3})

        hhmmss = sscanf(tokens{3},'%d:%d:%d');

        origin = origin + ...
            hours(hhmmss(1)) + ...
            minutes(hhmmss(2)) + ...
            seconds(hhmmss(3));
    end

    switch lower(tokens{1})

        case 'seconds'
            time = origin + seconds(raw);

        case 'hours'
            time = origin + hours(raw);

        case 'days'
            time = origin + days(raw);
    end
end

function mm = convertToMM(value,units)

    s = lower(strtrim(string(units)));

    if s=="m" || s=="meter" || s=="metre"

        mm = value*1000;

    elseif contains(s,"kg") && ...
            (contains(s,"m**-2") || ...
             contains(s,"m^-2") || ...
             contains(s,"m-2"))

        mm = value;

    elseif contains(s,"mm")

        mm = value;

    else
        error('Unsupported precipitation units: %s',units);
    end
end
