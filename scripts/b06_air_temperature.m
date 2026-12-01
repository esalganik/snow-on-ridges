function b06_air_temperature()
% Prepare Polarstern and CARRA2 air-temperature data for Figure 2.
process_polar();
process_carra();
end

function process_polar()
% =========================================================
% A52 - POLARSTERN AIR TEMPERATURE, MOSAiC LEGS 1-3
%
% Reads PANGAEA continuous surface meteorology (*.tab) files
% and combines their 'TTT [°C]' air-temperature observations.
%
% Output: daily mean and 7-day display mean, Aug 2019-May 2020.
% Gaps without measurements remain NaN; no interpolation.
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(projectDir,'data');
processedDir = fullfile(projectDir,'processed');

legs = 1:3;
startDate = datetime(2019,8,1,'TimeZone','UTC');
endDate   = datetime(2020,5,31,'TimeZone','UTC');

saveProcessed = true;  % true: save daily values for later comparisons
saveFigure = false;     % true: save PNG at 300 dpi

allTime = NaT(0,1,'TimeZone','UTC');
allTemp = zeros(0,1);
allLeg  = zeros(0,1);

for leg = legs
    file = fullfile(dataDir,sprintf('PS122-%d_cont_surf_meteorology.tab',leg));
    assert(isfile(file),'Missing meteorological file: %s',file);

    % PANGAEA files start with a variable-length /* ... */ metadata block.
    % Find the true tab-separated data header instead of assuming a line.
    fid = fopen(file,'rt');
    assert(fid>=0,'Cannot open %s',file);
    headerLine = 0;
    lineNumber = 0;
    while ~feof(fid)
        s = fgetl(fid);
        lineNumber = lineNumber+1;
        if ischar(s) && startsWith(s,sprintf('Date/Time\t'))
            headerLine = lineNumber;
            break
        end
    end
    fclose(fid);
    assert(headerLine>0,'Date/Time header not found: %s',file);

    % Read ONLY date/time and air temperature (TTT), not water temperature.
    opts = detectImportOptions(file,'FileType','text', ...
        'Delimiter','\t','NumHeaderLines',headerLine-1, ...
        'VariableNamingRule','preserve');
    names = string(opts.VariableNames);
    iTime = find(names=="Date/Time",1);
    iTemp = find(names=="TTT [°C]",1);
    assert(~isempty(iTime) && ~isempty(iTemp), ...
        'Expected Date/Time and TTT [°C] columns in %s',file);
    opts.SelectedVariableNames = cellstr(names([iTime iTemp]));
    opts = setvartype(opts,opts.SelectedVariableNames,'string');
    T = readtable(file,opts);

    time = datetime(string(T.(char(names(iTime)))), ...
        'InputFormat','yyyy-MM-dd''T''HH:mm','TimeZone','UTC');
    temp = str2double(string(T.(char(names(iTemp)))));

    valid = ~isnat(time) & isfinite(temp) & ...
        time>=startDate & time<endDate+days(1);
    fprintf('Leg %d: %d observations, %d valid in study window\n', ...
        leg,height(T),nnz(valid));

    allTime = [allTime; time(valid)]; %#ok<AGROW>
    allTemp = [allTemp; temp(valid)]; %#ok<AGROW>
    allLeg  = [allLeg; repmat(leg,nnz(valid),1)]; %#ok<AGROW>
end

assert(~isempty(allTime),'No valid air-temperature observations in legs 1-3.');

% Sort and remove any duplicated timestamps at leg boundaries.
[allTime,order] = sort(allTime);
allTemp = allTemp(order);
allLeg = allLeg(order);
[allTime,uniqueIdx] = unique(allTime,'stable');
allTemp = allTemp(uniqueIdx);
allLeg = allLeg(uniqueIdx);

% Calendar-day means; days with no observations remain NaN.
dailyDates = (startDate:days(1):endDate)';
dailyMeanC = nan(numel(dailyDates),1);
dailyN = zeros(numel(dailyDates),1);
obsDay = dateshift(allTime,'start','day');
[tf,dayIdx] = ismember(obsDay,dailyDates);
assert(all(tf),'Some timestamps fall outside the daily calendar.');

dailyMeanC = accumarray(dayIdx,allTemp,[numel(dailyDates),1], ...
    @(v) mean(v,'omitnan'),NaN);
dailyN = accumarray(dayIdx,1,[numel(dailyDates),1],@sum,0);

% 7-day running mean for VISUALIZATION only, never fill missing days.
daily7dayC = movmean(dailyMeanC,[3 3],'omitnan','Endpoints','shrink');
daily7dayC(dailyN==0) = NaN;

% Convenient workspace table for other scripts.
Polarstern = table(dailyDates,dailyMeanC,daily7dayC,dailyN, ...
    'VariableNames',{'Date','AirTempDaily_C','AirTemp7day_C','Nobservations'});

% Diagnostic temperature plot omitted.

fprintf('\nPolarstern daily air temperature: %d days with data, %d days without data\n', ...
    nnz(dailyN>0),nnz(dailyN==0));
fprintf('First valid: %s | Last valid: %s\n', ...
    datestr(min(allTime),'dd-mmm-yyyy'),datestr(max(allTime),'dd-mmm-yyyy'));
fprintf('Workspace table: Polarstern\n');

if saveProcessed
    if ~isfolder(processedDir),mkdir(processedDir);end
    matFile=fullfile(processedDir,'A52_Polarstern_air_temperature_legs1_3_processed.mat');
    save(matFile,'Polarstern','legs','-v7');
    fprintf('Saved processed daily series: %s\n',matFile);
end
end



function process_carra()
% ================================================================
% A56 - 2019-2020 NETCDF CARRA2 2-m AIR TEMPERATURE ALONG MOSAiC DRIFT
%       compared with Polarstern air temperature (PS122 legs 1-3)
%
% Inputs:
%   data\carra2_Ta_2019.nc
%   data\carra2_Ta_2020.nc
%   processed\A8_CARRA2_MOSAiC_daily_precipitation.mat
%     (daily floe positions at 09 UTC)
%   processed\A52_Polarstern_air_temperature_legs1_3_processed.mat
%     or original PS122-{1,2,3}_cont_surf_meteorology.tab files
%
% CARRA2 extraction: nearest native grid cell at each daily floe
% position; average ALL available temperature timesteps each day.
% Convert K to degrees C when indicated by NetCDF units.
% Compare 7-day centered daily means; no gap filling.
%
% First run: reimportRaw = true. Later: false to load MAT cache.
% Both CARRA2 sources must be NetCDF; no GRIB conversion required.
% ================================================================

reimportRaw = true;
saveProcessed = true;
saveFigure = false;

projectDir = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(projectDir,'data');
processedDir = fullfile(projectDir,'processed');
if ~isfolder(processedDir), mkdir(processedDir); end

nc2019 = fullfile(dataDir,'carra2_Ta_2019.nc');
nc2020 = fullfile(dataDir,'carra2_Ta_2020.nc');
trackCache = fullfile(processedDir,'A8_CARRA2_MOSAiC_daily_precipitation.mat');
polarCache = fullfile(processedDir,'A52_Polarstern_air_temperature_legs1_3_processed.mat');
outputMat = fullfile(processedDir,'A56_CARRA2_Polarstern_temperature_2019_2020.mat');
outputPng = fullfile(projectDir,'a56_carra2_polarstern_air_temperature_2019_2020.png');

startDate = datetime(2019,8,1,'TimeZone','UTC');
endDate = datetime(2020,5,31,'TimeZone','UTC');
allDates = (startDate:days(1):endDate)';
nDays = numel(allDates);

if reimportRaw
    assert(isfile(nc2019),'Missing 2019 NetCDF: %s',nc2019);
    assert(isfile(nc2020),'Missing 2020 NetCDF: %s',nc2020);
    assert(isfile(trackCache),['Missing b02 processed trajectory: %s\n' ...
        'Run the correct A8 script with reimportRaw=true once.'],trackCache);

    A = load(trackCache,'allDates','floeLat','floeLon');
    assert(all(isfield(A,{'allDates','floeLat','floeLon'})), ...
        'A8 cache lacks allDates/floeLat/floeLon.');
    at = A.allDates(:);
    if isempty(at.TimeZone),at.TimeZone='UTC';end
    [present,ix] = ismember(allDates,at);
    assert(all(present),'A8 trajectory dates do not cover August 2019-May 2020.');
    floeLat = double(A.floeLat(ix));
    floeLon = double(A.floeLon(ix));
    assert(all(isfinite(floeLat) & isfinite(floeLon)), ...
        'Missing floe coordinates in A8 trajectory.');

    sumTemp = zeros(nDays,1);
    nSamples = zeros(nDays,1);
    nearestKm = NaN(nDays,1);
    fileContributions = false(nDays,2);

    files = {nc2019,nc2020};
    for f=1:numel(files)
        ncFile=files{f};
        fprintf('\nImporting CARRA2 temperature from %s\n',ncFile);
        [fileSum,fileN,fileDist] = carra_extractTemperature( ...
            ncFile,allDates,floeLat,floeLon);
        % Guard against duplicated dates in the two year files.
        % The extractor already combines multiple native records within
        % each file; two distinct files should not cover the same day.
        if any(fileContributions(:,1) & fileN>0)
            error('2019 and 2020 NetCDFs overlap on calendar days. Check input periods.');
        end
        sumTemp = sumTemp + fileSum;
        nSamples = nSamples + fileN;
        fileContributions(:,f) = fileN>0;
        hasDist = isfinite(fileDist);
        nearestKm(hasDist) = fileDist(hasDist);
        fprintf('  Valid calendar days: %d, native records: %d\n', ...
            nnz(fileN>0),sum(fileN));
    end

    dailyC = sumTemp./nSamples;
    dailyC(nSamples==0) = NaN;
    smoothedC = movmean(dailyC,[3 3],'omitnan','Endpoints','shrink');
    smoothedC(nSamples==0) = NaN;   % Do not display unobserved days.

    for yy=[2019 2020]
        yearMask=year(allDates)==yy;
        fprintf('CARRA2 %d: %d valid days / %d requested days.\n', ...
            yy,nnz(nSamples(yearMask)>0),nnz(yearMask));
    end

    CARRA2 = table(allDates,dailyC,smoothedC,nSamples,nearestKm, ...
        'VariableNames',{'Date','AirTempDaily_C','AirTemp7day_C', ...
                         'Nsamples','NearestGridKm'});
    if saveProcessed
        save(outputMat,'CARRA2','floeLat','floeLon','-v7');
        fprintf('\nSaved processed CARRA2 temperature:\n%s\n',outputMat);
    end
else
    assert(isfile(outputMat),'Missing processed A56 cache: %s',outputMat);
    S=load(outputMat,'CARRA2');
    CARRA2=S.CARRA2;
end

% ================================================================
% POLARSTERN: A52 processed cache, or original 3 leg TAB files.
% ================================================================
if isfile(polarCache)
    S=load(polarCache,'Polarstern');
    assert(isfield(S,'Polarstern'), 'A52 MAT lacks Polarstern table.');
    Polarstern=S.Polarstern;
else
    fprintf('A52 cache not found; importing original Polarstern TAB files.\n');
    Polarstern = carra_importPolarstern(dataDir,allDates);
end

cDates=CARRA2.Date;
pDates=Polarstern.Date;
if ~isempty(cDates.TimeZone),cDates.TimeZone='';end
if ~isempty(pDates.TimeZone),pDates.TimeZone='';end

% Compare only genuinely overlapping calendar days.
[matched,pid]=ismember(cDates,pDates);
valid = matched & isfinite(CARRA2.AirTempDaily_C);
valid(matched) = valid(matched) & isfinite(Polarstern.AirTempDaily_C(pid(matched)));
resid = NaN(size(cDates));
resid(valid) = CARRA2.AirTempDaily_C(valid) - ...
    Polarstern.AirTempDaily_C(pid(valid));
valid = isfinite(resid);
fprintf('\n=====================================================\n');
fprintf('A56 - CARRA2 2-m TEMPERATURE VS POLARSTERN\n');
fprintf('=====================================================\n');
fprintf('CARRA2 days: %d / %d\n', ...
    nnz(isfinite(CARRA2.AirTempDaily_C)),numel(cDates));
fprintf('Polarstern days: %d / %d\n',nnz(isfinite(Polarstern.AirTempDaily_C)),height(Polarstern));
fprintf('Overlapping days: %d\n',nnz(valid));
if any(valid)
    fprintf('CARRA2 minus Polarstern daily bias: %+.2f C\n',mean(resid(valid)));
    fprintf('Daily RMSE: %.2f C\n',sqrt(mean(resid(valid).^2)));
    fprintf('Daily correlation: %.3f\n',corr( ...
        CARRA2.AirTempDaily_C(valid), ...
        Polarstern.AirTempDaily_C(pid(valid))));
end
fprintf('Nearest-grid distance (median): %.2f km\n', ...
    median(CARRA2.NearestGridKm,'omitnan'));

% Diagnostic CARRA2 temperature figure omitted.

% ================================================================
% LOCAL FUNCTIONS
% ================================================================
end

function [dailySum,dailyN,distKm] = carra_extractTemperature(file,daysUTC,driftLat,driftLon)
    info=ncinfo(file);
    names=string({info.Variables.Name});
    fprintf('  NetCDF variables: %s\n',strjoin(names,', '));
    % Typical names vary by CDS download format and conversion utility.
    tVar=carra_pickTempVariable(info);
    tinfo=ncinfo(file,tVar);
    dims=string({tinfo.Dimensions.Name});
    ndim=numel(dims);
    fprintf('  Temperature variable: %s; dimensions: %s\n', ...
        tVar,strjoin(dims,' x '));

    latVar=carra_pickName(names,["latitude","lat"]);
    lonVar=carra_pickName(names,["longitude","lon"]);
    if isempty(latVar) || isempty(lonVar)
        error(['Temperature file lacks latitude/longitude variables. ' ...
            'Inspect ncdisp(''%s'') to verify the grid.'],file);
    end
    li=ncinfo(file,latVar);lo=ncinfo(file,lonVar);
    lat=double(ncread(file,latVar));
    lon=double(ncread(file,lonVar));
    if isvector(lat) && isvector(lon)
        % Coordinate variables must have identifiable dimensions.
        assert(numel(li.Dimensions)==1 && numel(lo.Dimensions)==1, ...
            'Ambiguous 1D coordinate dimensions.');
        spatialDims=string({li.Dimensions(1).Name,lo.Dimensions(1).Name});
        [lat,lon]=ndgrid(lat(:),lon(:));
    else
        assert(isequal(size(lat),size(lon)), ...
            'Latitude/longitude arrays have inconsistent sizes.');
        spatialDims=string({li.Dimensions.Name});
        assert(isequal(spatialDims,string({lo.Dimensions.Name})), ...
            'Latitude and longitude dimensions differ.');
    end
    assert(numel(spatialDims)==2, ...
        'Expected a 2D geographic grid.');
    [isSpatial,spatialPos]=ismember(spatialDims,dims);
    assert(all(isSpatial) && numel(unique(spatialPos))==2, ...
        'Temperature spatial dimensions differ from coordinate dimensions.');

    % Time coordinate can be named 'time' or 'valid_time'.
    timeVar=carra_pickName(names,["valid_time","time"]);
    assert(~isempty(timeVar),'No time/valid_time coordinate in %s',file);
    tvinfo=ncinfo(file,timeVar);
    assert(numel(tvinfo.Dimensions)==1, ...
        'Expected a one-dimensional time coordinate.');
    timeDim=string(tvinfo.Dimensions(1).Name);
    timePos=find(dims==timeDim,1);
    assert(~isempty(timePos), ...
        'Temperature field does not use the time dimension.');
    ncTime=carra_decodeCFtime(double(ncread(file,timeVar)), ...
        string(ncreadatt(file,timeVar,'units')));
    ncTime=ncTime(:);

    % Do not silently select an extra non-singleton level/ensemble dim.
    keep=[spatialPos(:);timePos];
    other=setdiff(1:ndim,keep);
    for j=other
        assert(tinfo.Dimensions(j).Length==1, ...
            'Temperature has unsupported extra dimension %s (length %d).', ...
            dims(j),tinfo.Dimensions(j).Length);
    end
    units=string(carra_getAttribute(tinfo,'units'));
    fprintf('  Units: %s; native time records: %d\n',units,numel(ncTime));
    isKelvin=any(strcmpi(strtrim(units),["K","kelvin","degrees_kelvin"]));
    isCelsius=any(strcmpi(strtrim(units), ...
        ["degC","C","celsius","degree_Celsius","degrees_Celsius"]));
    assert(isKelvin || isCelsius, ...
        'Unsupported/ambiguous temperature units "%s" in %s',units,file);

    daysOfNC=dateshift(ncTime,'start','day');
    [validDay,dayIdx]=ismember(daysOfNC,daysUTC);
    validTimes=find(validDay);
    dailySum=zeros(numel(daysUTC),1);
    dailyN=zeros(numel(daysUTC),1);
    distKm=NaN(numel(daysUTC),1);
    if isempty(validTimes),return;end

    % Compute one nearest native cell per available day, using spherical
    % unit-vector distance, including longitudes around the dateline.
    goodGrid=isfinite(lat) & isfinite(lon) & abs(lat)<=90;
    assert(any(goodGrid(:)),'No valid geographic grid coordinates.');
    gridInd=find(goodGrid);
    glat=deg2rad(lat(gridInd));glon=deg2rad(lon(gridInd));
    gx=cos(glat).*cos(glon);
    gy=cos(glat).*sin(glon);
    gz=sin(glat);
    sampledCell=NaN(numel(daysUTC),1);
    sampledDays=unique(dayIdx(validTimes));
    for day=sampledDays(:)'
        phi=deg2rad(driftLat(day));lambda=deg2rad(driftLon(day));
        sx=cos(phi)*cos(lambda);
        sy=cos(phi)*sin(lambda);
        sz=sin(phi);
        [score,where]=max(gx*sx+gy*sy+gz*sz);
        sampledCell(day)=gridInd(where);
        distKm(day)=6371*acos(max(-1,min(1,score)));
    end

    % Read a single native-grid value at each available time.
    % This also supports hourly, 3-hourly, and daily input products.
    for k=validTimes(:)'
        day=dayIdx(k);
        [i,j]=ind2sub(size(lat),sampledCell(day));
        st=ones(1,ndim);ct=ones(1,ndim);
        st(spatialPos)=[i,j];
        st(timePos)=k;
        val=double(ncread(file,tVar,st,ct));
        if isempty(val) || ~isfinite(val),continue;end
        if isKelvin,val=val-273.15;end
        if val < -90 || val > 50,continue;end
        dailySum(day)=dailySum(day)+val;
        dailyN(day)=dailyN(day)+1;
    end
end

function name=carra_pickTempVariable(info)
    vars=info.Variables;
    names=string({vars.Name});
    candidates=["t2m","2t","2m_temperature","2m_air_temperature", ...
        "air_temperature_2m","temperature_2m","tas","t_2m","t2", ...
        "air_temperature","temperature","var167"];
    name=carra_pickName(names,candidates);
    if ~isempty(name),return;end
    % CF metadata fallback: temperature at 2 metres.
    matches=strings(0,1);
    for j=1:numel(vars)
        standard=lower(string(carra_getAttribute(vars(j),'standard_name')));
        longname=lower(string(carra_getAttribute(vars(j),'long_name')));
        if standard=="air_temperature" || ...
                (contains(longname,'temperature') && ...
                 (contains(longname,'2 m') || contains(longname,'2m') || ...
                  contains(longname,'two metre')))
            matches(end+1)=string(vars(j).Name); %#ok<AGROW>
        end
    end
    if numel(matches)==1
        name=char(matches(1));return;
    end
    error(['Unable to identify 2-m temperature unambiguously.\n' ...
        'Variables: %s\n' ...
        'Inspect ncdisp and add the correct temperature variable ' ...
        'to the candidates in pickTempVariable.'],strjoin(names,', '));
end

function name=carra_pickName(names,preferred)
    name='';
    for p=preferred(:)'
        j=find(strcmpi(names,p),1);
        if ~isempty(j),name=char(names(j));return;end
    end
end

function value=carra_getAttribute(varInfo,name)
    value='';
    att=varInfo.Attributes;
    j=find(strcmpi(string({att.Name}),name),1);
    if ~isempty(j),value=att(j).Value;end
end

function t=carra_decodeCFtime(raw,units)
    % Handles 'hours since 1900-01-01 00:00:00', etc.
    tok=regexp(char(units), ...
        '^(seconds?|minutes?|hours?|days?)\s+since\s+(\d{4}-\d{1,2}-\d{1,2})(?:[ T](\d{1,2}:\d{2}(?::\d{2}(?:\.\d+)?)?))?', ...
        'tokens','once','ignorecase');
    assert(~isempty(tok),'Unsupported NetCDF time units: %s',units);
    origin=datetime(tok{2},'InputFormat','yyyy-MM-dd','TimeZone','UTC');
    if numel(tok)>=3 && ~isempty(tok{3})
        hhmm=sscanf(tok{3},'%f:%f:%f');
        if numel(hhmm)>=1,origin=origin+hours(hhmm(1));end
        if numel(hhmm)>=2,origin=origin+minutes(hhmm(2));end
        if numel(hhmm)>=3,origin=origin+seconds(hhmm(3));end
    end
    unit=lower(tok{1});
    if startsWith(unit,'second'),t=origin+seconds(raw);
    elseif startsWith(unit,'minute'),t=origin+minutes(raw);
    elseif startsWith(unit,'hour'),t=origin+hours(raw);
    else,t=origin+days(raw);end
end

function Polarstern=carra_importPolarstern(dataDir,dailyDates)
    allTime=NaT(0,1,'TimeZone','UTC');allTemp=zeros(0,1);
    for leg=1:3
        path=fullfile(dataDir, ...
            sprintf('PS122-%d_cont_surf_meteorology.tab',leg));
        assert(isfile(path),'Missing Polarstern file: %s',path);
        fid=fopen(path,'rt');assert(fid>=0,'Cannot open %s',path);
        header=0;ln=0;
        while ~feof(fid)
            s=fgetl(fid);ln=ln+1;
            if ischar(s) && startsWith(s,sprintf('Date/Time\t'))
                header=ln;break;
            end
        end
        fclose(fid);
        assert(header>0,'No Date/Time header in %s',path);
        opts=detectImportOptions(path,'FileType','text', ...
            'Delimiter','\t','NumHeaderLines',header-1, ...
            'VariableNamingRule','preserve');
        names=string(opts.VariableNames);
        tt=find(names=="Date/Time",1);
        vv=find(names=="TTT [°C]",1);
        assert(~isempty(tt) && ~isempty(vv), ...
            'Missing air temperature or date/time column in %s',path);
        opts.SelectedVariableNames=cellstr(names([tt vv]));
        opts=setvartype(opts,opts.SelectedVariableNames,'string');
        tab=readtable(path,opts);
        t=datetime(string(tab.(char(names(tt)))), ...
            'InputFormat','yyyy-MM-dd''T''HH:mm','TimeZone','UTC');
        v=str2double(string(tab.(char(names(vv)))));
        ok=~isnat(t)&isfinite(v) & ...
            t>=dailyDates(1) & t<dailyDates(end)+days(1);
        allTime=[allTime;t(ok)]; %#ok<AGROW>
        allTemp=[allTemp;v(ok)]; %#ok<AGROW>
    end
    [allTime,order]=sort(allTime);allTemp=allTemp(order);
    [allTime,ix]=unique(allTime,'stable');allTemp=allTemp(ix);
    [ok,di]=ismember(dateshift(allTime,'start','day'),dailyDates);
    dailyC=accumarray(di(ok),allTemp(ok), ...
        [numel(dailyDates),1],@mean,NaN);
    n=accumarray(di(ok),1,[numel(dailyDates),1],@sum,0);
    sm=movmean(dailyC,[3 3],'omitnan','Endpoints','shrink');
    sm(n==0)=NaN;
    Polarstern=table(dailyDates,dailyC,sm,n, ...
        'VariableNames',{'Date','AirTempDaily_C','AirTemp7day_C','Nobservations'});
end
