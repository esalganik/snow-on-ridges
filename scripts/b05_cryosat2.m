% =========================================================
% A51 - CS2 MOSAiC FLOE TIME SERIES (FINAL)
%
% Uses CryoSat-2 year-round sea-ice-thickness files and extracts
% a regional mean around the MOSAiC floe position for each biweekly file.
%
% Final plotting choices requested:
%   - one fixed regional averaging radius of 129 km
%   - clearer sea-ice age panel (0 = FYI, 1 = SYI / older ice)
%   - ice freeboard and snow-surface freeboard combined in one panel
%   - ice-thickness axis reversed
%   - figure saved as 300-dpi PNG
%
% Saves one 300-dpi PNG and one reusable processed MAT file.
% =========================================================

%% USER SETTINGS
projectDir = fileparts(fileparts(mfilename('fullpath')));
cs2_dir = fullfile(projectDir,'data','CS2');
gpsFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_NSIDCback_P158_I3_20190801_20200531.csv');

% Save figures and processed series in the meteorological project.
save_dir = projectDir;
processed_dir = fullfile(projectDir,'processed');

study_start = datetime(2019,8,1);
study_end   = datetime(2020,5,31);

% Requested final single-radius product.
% Final user-selected extraction radius.
radius_km = 129;

% Plot appearance
lw_main = 1.8;
ms = 5;
fs = 11;
fig_w = 1100;
fig_h = 900;

%% FIND FILES
files = dir(fullfile(cs2_dir,'uit_sit_smlg_biweekly_v2north_polarstereo_80km_*_v2p0.nc'));
if isempty(files)
    error('No CS2 files found in:\n%s', cs2_dir);
end

file_dates = NaT(numel(files),1);
for i = 1:numel(files)
    tok = regexp(files(i).name,'_(\d{8})_v2p0\.nc$','tokens','once');
    if ~isempty(tok)
        file_dates(i) = datetime(tok{1},'InputFormat','yyyyMMdd');
    end
end

keep = ~isnat(file_dates) & file_dates >= study_start & file_dates <= study_end;
files = files(keep);
file_dates = file_dates(keep);

[file_dates, order] = sort(file_dates);
files = files(order);

if isempty(files)
    error('No CS2 files found in requested date range.');
end

%% LOAD MOSAiC TRAJECTORY (same track as used for CARRA2)
assert(isfile(gpsFile),'Missing MOSAiC trajectory: %s',gpsFile);
GPS = readtable(gpsFile,'VariableNamingRule','preserve');
if isdatetime(GPS.datetime)
    traj.time = GPS.datetime;
    traj.time.TimeZone = '';
else
    traj.time = datetime(string(GPS.datetime), ...
        'InputFormat','yyyy-MM-dd HH:mm:ss');
end
traj.lat = double(GPS.latitude(:));
traj.lon = double(GPS.longitude(:));
traj.source = gpsFile;
assert(numel(traj.time)==numel(traj.lat) && numel(traj.time)==numel(traj.lon), ...
    'A7 GPS date/coordinate length mismatch.');
[traj.time,order] = sort(traj.time(:));
traj.lat = traj.lat(order);
traj.lon = traj.lon(order);
assert(dateshift(min(traj.time),'start','day')<=study_start && ...
    max(traj.time)>=file_dates(end), ...
    'A7 GPS trajectory does not cover the selected CS2 dates.');

fprintf('Trajectory loaded: %s\n', traj.source);

%% PREALLOCATE
nF = numel(files);
Date = file_dates;
FloeLatitude  = nan(nF,1);
FloeLongitude = nan(nF,1);
GridDistanceKm = nan(nF,1);

IceType = nan(nF,1);
IceThickness_m = nan(nF,1);
IceFreeboard_m = nan(nF,1);
SnowDepth_m = nan(nF,1);
SnowSurfaceFreeboard_m = nan(nF,1);
SnowDensity_kgm3 = nan(nF,1);

N_type = nan(nF,1);
N_it   = nan(nF,1);
N_ifb  = nan(nF,1);
N_snow = nan(nF,1);
N_rho  = nan(nF,1);

%% MAIN LOOP
for i = 1:nF
    fpath = fullfile(files(i).folder, files(i).name);
    thisDate = file_dates(i);

    % Floe position from trajectory
    [floeLat, floeLon] = interpolate_trajectory(traj, thisDate);
    FloeLatitude(i) = floeLat;
    FloeLongitude(i) = floeLon;

    % Read coordinates
    lat = ncread(fpath,'latitude');
    lon = ncread(fpath,'longitude');

    % Distances to all grid cells
    dist_km = gc_distance_km(floeLat, floeLon, lat, lon);
    GridDistanceKm(i) = min(dist_km(:));
    inRad = dist_km <= radius_km;

    % Read variables
    vType  = read_var_safe(fpath,'sea_ice_type');
    vIT    = read_var_safe(fpath,'sea_ice_thickness');
    vIFB   = read_var_safe(fpath,'sea_ice_freeboard');
    vSnow  = read_var_safe(fpath,'snow_depth');
    vRho   = read_var_safe(fpath,'snow_density');

    % Remove fill values and impossible values
    vType = clean_grid(vType, -1e9, 1e9);
    vIT   = clean_grid(vIT,   0, 20);
    vIFB  = clean_grid(vIFB,  0, 3);
    vSnow = clean_grid(vSnow, 0, 3);
    vRho  = clean_grid(vRho, 50, 700);

    % Regional means
    IceType(i)       = mean(vType(inRad), 'omitnan');
    IceThickness_m(i)= mean(vIT(inRad),   'omitnan');
    IceFreeboard_m(i)= mean(vIFB(inRad),  'omitnan');
    SnowDepth_m(i)   = mean(vSnow(inRad), 'omitnan');
    SnowDensity_kgm3(i)= mean(vRho(inRad),'omitnan');

    if isfinite(IceFreeboard_m(i)) && isfinite(SnowDepth_m(i))
        SnowSurfaceFreeboard_m(i) = IceFreeboard_m(i) + SnowDepth_m(i);
    end

    N_type(i) = sum(isfinite(vType(inRad)));
    N_it(i)   = sum(isfinite(vIT(inRad)));
    N_ifb(i)  = sum(isfinite(vIFB(inRad)));
    N_snow(i) = sum(isfinite(vSnow(inRad)));
    N_rho(i)  = sum(isfinite(vRho(inRad)));

    fprintf('%s | %.2f N, %.2f E | nearest cell %.1f km | type %.3f, ice %.2f m, IFB %.3f m, snow %.3f m, rho %.0f\n', ...
        datestr(thisDate,'dd-mmm-yyyy'), floeLat, floeLon, GridDistanceKm(i), ...
        IceType(i), IceThickness_m(i), IceFreeboard_m(i), SnowDepth_m(i), SnowDensity_kgm3(i));
end

%% STORE TABLE
CS2 = table(Date, FloeLatitude, FloeLongitude, GridDistanceKm, ...
    IceType, IceThickness_m, IceFreeboard_m, SnowDepth_m, ...
    SnowSurfaceFreeboard_m, SnowDensity_kgm3, ...
    N_type, N_it, N_ifb, N_snow, N_rho);

% Cache the exact sampled values and their provenance for later figures.
% CS2 contains the raw numerical type index (0=FYI, 1=MYI),
% thickness, ice and snow-surface freeboard, snow depth, density,
% trajectory coordinates, nearest-cell distances and valid-cell counts.
if ~isfolder(processed_dir), mkdir(processed_dir); end
cacheFile = fullfile(processed_dir, ...
    sprintf('A51_CS2_MOSAiC_%dkm_processed.mat',radius_km));
sourceProduct = 'UiT year-round CryoSat-2 SIT v2p0, biweekly 80-km grid';
sourceFolder = cs2_dir;
trajectoryFile = gpsFile;
extractionRadiusKm = radius_km;
sourceFilenames = string({files.name})';
processingNote = ['Unweighted arithmetic mean of all valid grid nodes ' ...
    'within the geodesic radius, independently per variable. ' ...
    'Original non-interpolated sea_ice_thickness and sea_ice_freeboard. ' ...
    'SnowSurfaceFreeboard_m = regional mean ice freeboard + ' ...
    'regional mean snow depth; no temporal smoothing.'];
save(cacheFile,'CS2','extractionRadiusKm','sourceProduct', ...
    'sourceFolder','trajectoryFile','sourceFilenames','processingNote');
fprintf('Saved processed CS2 time series: %s\n',cacheFile);

%% Diagnostic CryoSat-2 figure omitted.

%% SUMMARY
fprintf('\n============================================================\n')
fprintf('A51 - CS2 MOSAiC FLOE FINAL TIMESERIES\n')
fprintf('============================================================\n')
fprintf('CS2 folder: %s\n', cs2_dir)
fprintf('Files in date range: %d\n', nF)
fprintf('Extraction radius: %d km\n', radius_km)
fprintf('Trajectory source: %s\n', traj.source)
fprintf('Mean number of valid cells: type %.1f | SIT %.1f | IFB %.1f | snow %.1f | rho %.1f\n', ...
    mean(N_type,'omitnan'), mean(N_it,'omitnan'), mean(N_ifb,'omitnan'), ...
    mean(N_snow,'omitnan'), mean(N_rho,'omitnan'))
fprintf('Workspace table: CS2\n')
fprintf('Saved MAT cache: %s\n',cacheFile)

% =========================================================
% LOCAL FUNCTIONS
% =========================================================
function [lat, lon] = interpolate_trajectory(traj, targetDate)
    tNum = datenum(traj.time);
    targetNum = datenum(targetDate);
    lat = interp1(tNum, traj.lat, targetNum, 'linear', 'extrap');
    lon = interp1(tNum, traj.lon, targetNum, 'linear', 'extrap');
end

function out = read_var_safe(fpath, varname)
    out = ncread(fpath, varname);
    out = double(out);
end

function x = clean_grid(x, vmin, vmax)
    x(~isfinite(x)) = NaN;
    x(abs(x) > 1e20) = NaN;
    x(x < vmin | x > vmax) = NaN;
end

function d = gc_distance_km(lat1, lon1, lat2, lon2)
    R = 6371.0;
    lat1 = deg2rad(lat1);
    lon1 = deg2rad(lon1);
    lat2 = deg2rad(lat2);
    lon2 = deg2rad(lon2);
    dlat = lat2 - lat1;
    dlon = lon2 - lon1;
    a = sin(dlat/2).^2 + cos(lat1).*cos(lat2).*sin(dlon/2).^2;
    c = 2*atan2(sqrt(a),sqrt(1-a));
    d = R*c;
end
