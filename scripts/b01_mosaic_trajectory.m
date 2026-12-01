function b01_mosaic_trajectory()
% Prepare MOSAiC trajectory data for Figure 2.
process_gps();
process_drift();
end

function process_gps()

% =========================================================
% A4 - MERGE MOSAiC GPS TRAJECTORY
%
% 2019P158: 30 Sep 2019 until first 2019I3 observation
% 2019I3:  from 10 Oct 2019 through 31 May 2020
%
% GPS timestamps are UTC.
% =========================================================

% ---------------------------------------------------------
% Directories
% ---------------------------------------------------------
projectDir = fileparts(fileparts(mfilename('fullpath')));

dataDir = fullfile(projectDir,'data','GPS');

outFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_P158_I3_20190930_20200531.csv');

processedDir = fullfile(projectDir,'processed');

if ~isfolder(processedDir)
    mkdir(processedDir);
end

% ---------------------------------------------------------
% Load the two GPS tracks
% ---------------------------------------------------------
fileP = dir(fullfile(dataDir,'*2019P158.csv'));
fileI = dir(fullfile(dataDir,'*2019I3.csv'));

assert(isscalar(fileP),'2019P158 GPS file not found or ambiguous.');
assert(isscalar(fileI),'2019I3 GPS file not found or ambiguous.');

P = gps_readGPS(fullfile(dataDir,fileP(1).name));
I = gps_readGPS(fullfile(dataDir,fileI(1).name));

assert(~isempty(P.time),'2019P158 has no valid GPS positions.');
assert(~isempty(I.time),'2019I3 has no valid GPS positions.');

% ---------------------------------------------------------
% Select observation period
% ---------------------------------------------------------
startDate = datetime(2019,9,30,0,0,0,'TimeZone','UTC');
endDate   = datetime(2020,6,1,0,0,0,'TimeZone','UTC');

% Switch directly to 2019I3 when its GPS record begins
switchDate = I.time(1);

useP = P.time >= startDate & P.time < switchDate;
useI = I.time >= switchDate & I.time < endDate;

assert(any(useP),'No 2019P158 observations before switch date.');
assert(any(useI),'No 2019I3 observations in selected period.');

% ---------------------------------------------------------
% Merge observations
% ---------------------------------------------------------
time = [P.time(useP); I.time(useI)];

latitude = [P.lat(useP); I.lat(useI)];
longitude = [P.lon(useP); I.lon(useI)];

source = [
    repmat("2019P158",nnz(useP),1);
    repmat("2019I3",nnz(useI),1)
];

% Sort chronologically
[time,idx] = sort(time);

latitude = latitude(idx);
longitude = longitude(idx);
source = source(idx);

% Remove duplicate timestamps
[time,idx] = unique(time,'stable');

latitude = latitude(idx);
longitude = longitude(idx);
source = source(idx);

% ---------------------------------------------------------
% Create output table
% ---------------------------------------------------------
GPS = table(time,latitude,longitude,source, ...
    'VariableNames', ...
    {'datetime','latitude','longitude','source'});

% ---------------------------------------------------------
% Check temporal gaps
% ---------------------------------------------------------
dtHours = hours(diff(time));

gapIdx = find(dtHours > 24);

% Distance at buoy transition (between consecutive fixes)
lastP = find(source=="2019P158",1,'last');
firstI = find(source=="2019I3",1,'first');

transitionKm = NaN;
transitionHours = NaN;

if ~isempty(lastP) && ~isempty(firstI)

    transitionKm = gps_haversine( ...
        latitude(lastP),longitude(lastP), ...
        latitude(firstI),longitude(firstI));

    transitionHours = hours(time(firstI)-time(lastP));
end

% ---------------------------------------------------------
% Command Window summary
% ---------------------------------------------------------
fprintf('\n');
fprintf('============================================\n');
fprintf('MOSAiC MERGED GPS TRACK\n');
fprintf('============================================\n');

fprintf('2019P158: %d observations\n',nnz(source=="2019P158"));
fprintf('2019I3:   %d observations\n',nnz(source=="2019I3"));
fprintf('Total:    %d observations\n',height(GPS));

fprintf('\nFirst GPS: %s\n',char(string(time(1))));
fprintf('Last GPS:  %s\n',char(string(time(end))));
fprintf('Switch:    %s\n',char(string(switchDate)));

fprintf('\nTransition between consecutive GPS fixes:\n');
fprintf('Time difference: %.2f hours\n',transitionHours);
fprintf('Position difference: %.2f km\n',transitionKm);

fprintf('\nGPS gaps longer than 24 hours: %d\n',numel(gapIdx));

for k = 1:numel(gapIdx)

    j = gapIdx(k);

    fprintf('%s to %s: %.1f hours\n', ...
        char(string(time(j))), ...
        char(string(time(j+1))), ...
        dtHours(j));
end

% ---------------------------------------------------------
% Save merged GPS table in PROJECT directory
% ---------------------------------------------------------
writetable(GPS,outFile);

fprintf('\nSaved:\n%s\n',outFile);

% ---------------------------------------------------------
% Plot omitted: this script prepares the GPS data only.

% =========================================================
% Local functions
% =========================================================
end

function G = gps_readGPS(filename)

    T = readtable(filename, ...
        'VariableNamingRule','preserve');

    names = lower(regexprep( ...
        string(T.Properties.VariableNames), ...
        '[^a-zA-Z0-9]',''));

    it = find(names=="datetime",1);
    ila = find(names=="latitude",1);
    ilo = find(names=="longitude",1);

    assert(~isempty(it) && ~isempty(ila) && ~isempty(ilo), ...
        'Unexpected GPS columns in %s',filename);

    raw = T{:,it};

    % All Bliss GPS timestamps are reported in UTC
    if isdatetime(raw)
        t = raw;
        t.TimeZone = 'UTC';
    else
        t = datetime(string(raw), ...
            'TimeZone','UTC');
    end

    lat = double(T{:,ila});
    lon = double(T{:,ilo});

    good = ~isnat(t) & ...
        isfinite(lat) & isfinite(lon) & ...
        abs(lat)<=90 & abs(lon)<=180;

    t = t(good);
    lat = lat(good);
    lon = lon(good);

    [t,idx] = sort(t);

    lat = lat(idx);
    lon = lon(idx);

    [t,idx] = unique(t,'stable');

    lat = lat(idx);
    lon = lon(idx);

    G.time = t(:);
    G.lat = lat(:);
    G.lon = lon(:);
end

function d = gps_haversine(lat1,lon1,lat2,lon2)

    R = 6371; % Earth radius, km

    phi1 = deg2rad(lat1);
    phi2 = deg2rad(lat2);

    dphi = deg2rad(lat2-lat1);
    dlambda = deg2rad(lon2-lon1);

    a = sin(dphi/2).^2 + ...
        cos(phi1).*cos(phi2).*sin(dlambda/2).^2;

    a = min(1,max(0,a));

    d = 2*R*atan2(sqrt(a),sqrt(1-a));
end

function process_drift()
% =========================================================
% A5 - MOSAiC BACK-TRAJECTORY FROM NSIDC DAILY ICE MOTION
%
% Reconstruct 01 Aug - 29 Sep 2019 backward from the first
% observed 2019P158 position on 30 Sep 2019.
% Then append the existing observed P158/I3 GPS track.
%
% NSIDC-0116 v4.1: u,v are EASE-Grid x/y velocities (cm/s).
% The Northern EASE-Grid uses LAEA on a sphere, R=6371228 m.
% Daily means are integrated in 24-hour backward steps.
% Approximate trajectory; does not reproduce Itkin's method
% exactly or resolve within-day ice motion.
%
% Saves ONE CSV in the project folder, never dataset folders.
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(projectDir,'data');

ncFiles = dir(fullfile(dataDir, ...
    'icemotion_daily_nh_25km_20190101_20191231_v4.1*.nc'));
assert(isscalar(ncFiles), ...
    'Expected exactly one NSIDC 2019 NetCDF file in data folder.');
ncFile = fullfile(dataDir,ncFiles(1).name);

gpsFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_P158_I3_20190930_20200531.csv');
assert(isfile(gpsFile),'Merged GPS CSV not found. Run b01 first.');

% ---------------------------------------------------------
% Read observed GPS: coordinates in decimal degrees, UTC.
% ---------------------------------------------------------
T = readtable(gpsFile,'VariableNamingRule','preserve');
rawTime = T.datetime;
if isdatetime(rawTime)
    obsTime = rawTime;
    obsTime.TimeZone = 'UTC';
else
    obsTime = datetime(string(rawTime),'TimeZone','UTC');
end
obsLat = double(T.latitude);
obsLon = double(T.longitude);
obsSource = string(T.source);

[obsTime,order] = sort(obsTime);
obsLat = obsLat(order);
obsLon = obsLon(order);
obsSource = obsSource(order);
valid = ~isnat(obsTime) & isfinite(obsLat) & isfinite(obsLon);
obsTime = obsTime(valid);
obsLat = obsLat(valid);
obsLon = obsLon(valid);
obsSource = obsSource(valid);
assert(~isempty(obsTime),'No valid observed GPS positions.');

anchorTime = obsTime(1);
assert(dateshift(anchorTime,'start','day') == ...
    datetime(2019,9,30,'TimeZone','UTC'), ...
    'Expected merged GPS to begin on 30 September 2019.');

% ---------------------------------------------------------
% Read NSIDC grid and times. Projected x,y are METERS.
% ---------------------------------------------------------
x = double(ncread(ncFile,'x'));
y = double(ncread(ncFile,'y'));
x = x(:); y = y(:);
assert(all(isfinite(x)) && all(isfinite(y)), ...
    'Invalid x/y grid coordinates.');

rawNCtime = double(ncread(ncFile,'time'));
unitString = string(ncreadatt(ncFile,'time','units'));
timesNC = drift_parseNCTime(rawNCtime,unitString);

% 01 Aug at same UTC clock time as first GPS fix.
firstDate = datetime(2019,8,1,'TimeZone','UTC');
numSteps = days(dateshift(anchorTime,'start','day')-firstDate);
assert(numSteps==60,'Unexpected number of back-trajectory days.');

backTime = NaT(numSteps,1,'TimeZone','UTC');
backLat  = NaN(numSteps,1);
backLon  = NaN(numSteps,1);
speed    = NaN(numSteps,1);

% NSIDC EASE-Grid North, EPSG:3408, spherical LAEA.
R = 6371228;
[X,Y] = drift_ll2ease(obsLat(1),obsLon(1),R);

fprintf('\nNSIDC MOSAiC BACK-TRAJECTORY\n');
fprintf('Anchor: %s, %.5f N, %.5f E\n', ...
    char(string(anchorTime)),obsLat(1),obsLon(1));
fprintf('NSIDC file: %s\n',ncFiles(1).name);

% ---------------------------------------------------------
% Backward integration: daily velocity for date D is used
% to move from D+1 back to D, with 24-hour integration.
% ---------------------------------------------------------
for step=1:numSteps
    targetTime = anchorTime-days(step);
    targetDate = dateshift(targetTime,'start','day');
    iTime = find(dateshift(timesNC,'start','day')==targetDate,1);
    assert(~isempty(iTime),'Missing NSIDC date %s',char(string(targetDate)));

    % Nearest 25 km grid cell to the CURRENT backtracked position.
    [~,ix] = min(abs(x-X));
    [~,iy] = min(abs(y-Y));

    u = drift_readGridValue(ncFile,'u',ix,iy,iTime); % cm/s, grid x
    v = drift_readGridValue(ncFile,'v',ix,iy,iTime); % cm/s, grid y

    assert(isfinite(u) && isfinite(v) && abs(u)<500 && abs(v)<500, ...
        'Missing or implausible ice motion on %s at x=%d y=%d', ...
        char(string(targetDate)),ix,iy);

    speed(step) = hypot(u,v)/100; % m/s
    X = X - u*86400/100;
    Y = Y - v*86400/100;

    [lat,lon] = drift_ease2ll(X,Y,R);
    backTime(step) = targetTime;
    backLat(step) = lat;
    backLon(step) = lon;
end

% Reverse backward-computed positions to chronological order.
backTime = flipud(backTime);
backLat = flipud(backLat);
backLon = flipud(backLon);

% ---------------------------------------------------------
% Join reconstructed August/September positions to the
% unmodified original observations (P158 and I3).
% ---------------------------------------------------------
allTime = [backTime; obsTime];
latitude = [backLat; obsLat];
longitude = [backLon; obsLon];
source = [repmat("NSIDC_backtrajectory",numSteps,1); obsSource];

GPS = table(allTime,latitude,longitude,source, ...
    'VariableNames',{'datetime','latitude','longitude','source'});

outFile = fullfile(projectDir,'processed', ...
    'MOSAiC_GPS_NSIDCback_P158_I3_20190801_20200531.csv');
writetable(GPS,outFile);

fprintf('Backtracked days: %d\n',numSteps);
fprintf('01 Aug 2019: %.5f N, %.5f E\n',backLat(1),backLon(1));
fprintf('Backtracking speed: median %.3f m/s, maximum %.3f m/s\n', ...
    median(speed),max(speed));
fprintf('Combined positions: %d\n',height(GPS));
fprintf('Saved: %s\n',outFile);

% ---------------------------------------------------------
% Diagnostic trajectory plot omitted.

% =========================================================
% Local functions
% =========================================================
end

function val = drift_readGridValue(file,varName,ix,iy,it)
    % Find dimension order in the NetCDF instead of assuming x,y,time.
    info = ncinfo(file,varName);
    dims = lower(string({info.Dimensions.Name}));
    ixDim = find(dims=="x",1);
    iyDim = find(dims=="y",1);
    itDim = find(dims=="time",1);
    assert(~isempty(ixDim) && ~isempty(iyDim) && ~isempty(itDim), ...
        '%s must have x, y, and time dimensions.',varName);
    start = ones(1,numel(dims));
    start(ixDim)=ix; start(iyDim)=iy; start(itDim)=it;
    val = double(ncread(file,varName,start,ones(size(start))));
    if abs(val)>=999 || ~isfinite(val)
        val=NaN;
    end
end

function t = drift_parseNCTime(values,units)
    s = lower(strtrim(char(units)));
    m = regexp(s,'(days|hours|seconds) since (\d{4}-\d{2}-\d{2})', ...
        'tokens','once');
    assert(~isempty(m),'Unsupported NetCDF time units: %s',s);
    origin = datetime(m{2},'InputFormat','yyyy-MM-dd','TimeZone','UTC');
    switch m{1}
        case 'days',    t=origin+days(values);
        case 'hours',   t=origin+hours(values);
        case 'seconds', t=origin+seconds(values);
    end
    t=t(:);
end

function [x,y] = drift_ll2ease(lat,lon,R)
    % Spherical polar Lambert azimuthal equal-area, North Pole,
    % longitude of origin = 0 degrees (NSIDC original EASE-Grid).
    phi=deg2rad(lat);
    lam=deg2rad(lon);
    rho=2*R*sin((pi/2-phi)/2);
    x=rho.*sin(lam);
    y=-rho.*cos(lam);
end

function [lat,lon] = drift_ease2ll(x,y,R)
    rho=hypot(x,y);
    assert(rho<=2*R,'Backtracked point is outside projection domain.');
    phi=pi/2-2*asin(rho/(2*R));
    lam=atan2(x,-y);
    lat=rad2deg(phi);
    lon=mod(rad2deg(lam)+180,360)-180;
end
