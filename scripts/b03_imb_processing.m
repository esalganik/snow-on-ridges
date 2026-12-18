% =========================================================
% A13 V2 - MOSAiC IMB / SnowModel-LG / CARRA2, 15 ALS SCANS
%
% 1. Compare MERRA2 5x5 spatial mean with 5, 10, 15, 20 d
%    temporal averaging and report smoothing sensitivity.
% 2. Compare observed IMB snow depth (stored ensemble, no
%    additional smoothing) against SMLG and CARRA2.
% 3. Test at the BUOY level whether snow accumulation
%    depends on (a) reference ice thickness or (b) ice
%    thickness change. Use only paired, same-buoy records.
%
% Caches in /processed. New SMLG raw 5x5 cache is created
% once to avoid repeated NetCDF extraction and to prevent
% smoothing an already 5-day-smoothed series twice.
% Save processed IMB, CARRA2 and SnowModel-LG datasets.
% Plotting is handled separately by b09_Fig1_forcing.m.
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));
modelDir = fullfile(projectDir,'data','SnowModel-LG');
processedDir = fullfile(projectDir,'processed');
if ~isfolder(processedDir), mkdir(processedDir); end

imbFile = fullfile(projectDir,'data','MOSAiC_IMB_extended_v1.nc');
merraFile = fullfile(modelDir, 'SM_snod_MERRA2_01Aug1980-31Jul2021_v01.nc');
carraFile = fullfile(processedDir,'A8_CARRA2_MOSAiC_daily_precipitation.mat');
carraCache = fullfile(processedDir,'A12_CARRA2_MOSAiC_daily_processed.mat');
smlgRawCache = fullfile(processedDir,'A13_MERRA2_SMLG_5x5_raw_processed.mat');
imbCache = fullfile(processedDir,'A13_IMB_snow_ice_processed.mat');

figureMain = fullfile(projectDir,'figures','A13_IMB_SMLG_CARRA2_15_ALS_v2.png');
figureSmooth = fullfile(projectDir,'figures','A13_SMLG_smoothing_sensitivity.png');
figureIce = fullfile(projectDir,'figures','A13_IMB_ice_thickness_snow_accumulation.png');

alsDates = datetime([ ...
    "2019-10-02"; "2019-10-20"; "2019-12-24"; "2019-12-25"; ...
    "2020-01-07"; "2020-01-21"; "2020-01-28"; "2020-02-04"; ...
    "2020-02-12"; "2020-02-17"; "2020-02-27"; "2020-03-21"; ...
    "2020-04-08"; "2020-04-23"; "2020-05-10"], ...
    'InputFormat','yyyy-MM-dd','TimeZone','UTC');
startDate = datetime(2019,8,1,'TimeZone','UTC');
endDate = datetime(2020,5,31,'TimeZone','UTC');
dates = (startDate:days(1):endDate)';
[found,alsIdx] = ismember(alsDates,dates);
assert(all(found),'ALS dates do not match daily dates.');

spatialHalfWindow = 2; % 5x5 25-km SnowModel-LG cells
smoothingDays = [5 10 15 20];
selectedDays = 15; % primary plot only; check sensitivity table

fprintf('\n============================================\n');
fprintf('A13 V2 - IMB SNOW / ICE, SMLG SENSITIVITY\n');
fprintf('============================================\n');

% =========================================================
% CARRA2: reuse previous processed cache; rebuild if absent
% =========================================================
validCarra = false;
if isfile(carraCache)
    try
        C = load(carraCache,'dates','snowMM','lat','lon');
        validCarra = isequal(C.dates(:),dates) && ...
            numel(C.snowMM)==numel(dates) && ...
            numel(C.lat)==numel(dates) && numel(C.lon)==numel(dates);
    catch
        validCarra = false;
    end
end
if validCarra
    snowMM = C.snowMM(:); lat = C.lat(:); lon = C.lon(:);
    fprintf('CARRA2: loaded processed cache.\n');
else
    fprintf('CARRA2: processing A8 daily series.\n');
    assert(isfile(carraFile),'Missing A8 CARRA2 cache: %s',carraFile);
    A = load(carraFile,'allDates','solidMM','floeLat','floeLon');
    sourceDates = A.allDates(:); sourceDates.TimeZone = 'UTC';
    sel = sourceDates>=startDate & sourceDates<=endDate;
    assert(isequal(sourceDates(sel),dates),'A8 CARRA2 dates unexpected.');
    snowMM = max(0,double(A.solidMM(sel)));
    lat = double(A.floeLat(sel)); lon = double(A.floeLon(sel));
    snowMM=snowMM(:); lat=lat(:); lon=lon(:);
    save(carraCache,'dates','snowMM','lat','lon');
end
rhoSnow = 239.78 + 0.35*days(dates-startDate); % kg/m3
cumulativeMM = cumsum(snowMM);

% =========================================================
% SMLG: cache UNSMOOTHED daily 5x5 mean, then smooth once
% =========================================================
validRaw = false;
if isfile(smlgRawCache)
    try
        G = load(smlgRawCache,'dates','rawDepthCM','spatialHalfSaved');
        validRaw = isequal(G.dates(:),dates) && ...
            numel(G.rawDepthCM)==numel(dates) && ...
            G.spatialHalfSaved==spatialHalfWindow;
    catch
        validRaw = false;
    end
end
if validRaw
    rawDepthCM = G.rawDepthCM(:);
    fprintf('MERRA2: loaded unsmoothed 5x5 processed cache.\n');
else
    fprintf('MERRA2: extracting daily 5x5 means from NetCDF (once).\n');
    rawDepthCM = 100*extractSnowModel(merraFile,dates,lat,lon,spatialHalfWindow);
    spatialHalfSaved=spatialHalfWindow;
    save(smlgRawCache,'dates','rawDepthCM','spatialHalfSaved');
    fprintf('Saved new daily 5x5 cache: %s\n',smlgRawCache);
end
modelSeries = NaN(numel(dates),numel(smoothingDays));
for q=1:numel(smoothingDays)
    modelSeries(:,q) = movmean(rawDepthCM,smoothingDays(q), ...
        'omitnan','Endpoints','shrink');
end
selectedCol = find(smoothingDays==selectedDays,1);
smlgDepthCM = modelSeries(:,selectedCol);

% =========================================================
% IMB: native snow/ice per buoy + pre-smoothed ensemble
% =========================================================
validImb = false;
if isfile(imbCache)
    try
        B = load(imbCache);
        required = {'imbTime','imbMeanCM','imbStdCM','imbN', ...
                    'buoySnowCM','buoyIceCM','snowIncluded','iceIncluded', ...
                    'labels','sourceStamp'};
        validImb = all(isfield(B,required));
        if validImb
            fileInfo = dir(imbFile);
            validImb = ~isempty(fileInfo) && ...
                fileInfo.bytes==B.sourceStamp.bytes && ...
                fileInfo.datenum==B.sourceStamp.datenum && ...
                numel(B.imbTime)==numel(B.imbMeanCM) && ...
                size(B.buoySnowCM,2)==numel(B.imbTime) && ...
                isequal(size(B.buoySnowCM),size(B.buoyIceCM));
        end
    catch
        validImb = false;
    end
end
if validImb
    imbTime=B.imbTime(:); imbMeanCM=B.imbMeanCM(:);
    imbStdCM=B.imbStdCM(:); imbN=B.imbN(:);
    buoySnowCM=B.buoySnowCM; buoyIceCM=B.buoyIceCM;
    snowIncluded=B.snowIncluded(:); iceIncluded=B.iceIncluded(:);
    labels=B.labels(:);
    fprintf('IMB: loaded snow + ice processed cache.\n');
else
    assert(isfile(imbFile),'Missing IMB NetCDF: %s',imbFile);
    fprintf('IMB: importing processed ensemble and individual buoys.\n');
    variables=string({ncinfo(imbFile).Variables.Name});
    mustHave=["time","snow_depth_mean","snow_depth_std", ...
        "snow_depth_N","snow_ensemble_included", ...
        "ice_ensemble_included","snow_thick","ice_thick","imb_lbl"];
    assert(all(ismember(mustHave,variables)), ...
        'IMB file missing one or more expected variables.');
    imbTime=readIMBTime(imbFile,'time'); imbTime=imbTime(:);
    imbMeanCM=100*double(ncread(imbFile,'snow_depth_mean'));
    imbStdCM=100*double(ncread(imbFile,'snow_depth_std'));
    imbN=double(ncread(imbFile,'snow_depth_N'));
    imbMeanCM=imbMeanCM(:); imbStdCM=imbStdCM(:); imbN=imbN(:);
    snowIncluded=logical(ncread(imbFile,'snow_ensemble_included'));
    iceIncluded=logical(ncread(imbFile,'ice_ensemble_included'));
    snowIncluded=snowIncluded(:); iceIncluded=iceIncluded(:);
    labels=string(ncread(imbFile,'imb_lbl')); labels=labels(:);
    nB=numel(labels); nt=numel(imbTime);
    assert(numel(snowIncluded)==nB && numel(iceIncluded)==nB);
    buoySnowCM=100*reshape(double(ncread(imbFile,'snow_thick')),nB,nt);
    buoyIceCM=100*reshape(double(ncread(imbFile,'ice_thick')),nB,nt);
    buoySnowCM(~snowIncluded,:)=NaN;
    buoyIceCM(~iceIncluded,:)=NaN;
    buoySnowCM(buoySnowCM<0)=NaN;
    buoyIceCM(buoyIceCM<=0)=NaN;
    info=dir(imbFile);
    sourceStamp=struct('bytes',info.bytes,'datenum',info.datenum);
    save(imbCache,'imbTime','imbMeanCM','imbStdCM','imbN', ...
        'buoySnowCM','buoyIceCM','snowIncluded','iceIncluded', ...
        'labels','sourceStamp','-v7.3');
    fprintf('Saved IMB snow + ice cache.\n');
end
if isempty(imbTime.TimeZone), imbTime.TimeZone='UTC'; end
imbMeanCM(imbN<1)=NaN;
imbStdCM(imbN<2)=NaN;

% Daily buoy means; never smooth stored IMB ensemble again.
% Daily values are taken from valid hourly observations only.
nBuoy=size(buoySnowCM,1); nDate=numel(dates);
dailySnowCM=NaN(nBuoy,nDate); dailyIceCM=NaN(nBuoy,nDate);
[isDaily,dayIdx]=ismember(dateshift(imbTime,'start','day'),dates);
for k=1:nDate
    jj=isDaily & dayIdx==k;
    if any(jj)
        dailySnowCM(:,k)=mean(buoySnowCM(:,jj),2,'omitnan');
        dailyIceCM(:,k)=mean(buoyIceCM(:,jj),2,'omitnan');
    end
end

% Stored ensemble at noon on each ALS date (no further smoothing).
imbAtALS=NaN(numel(alsDates),1);
imbStdAtALS=NaN(numel(alsDates),1);
imbNatALS=zeros(numel(alsDates),1);
for k=1:numel(alsDates)
    [dist,j]=min(abs(hours(imbTime-(alsDates(k)+hours(12)))));
    if ~isempty(j) && dist<=12
        imbAtALS(k)=imbMeanCM(j);
        imbStdAtALS(k)=imbStdCM(j);
        imbNatALS(k)=imbN(j);
    end
end

% Shared reference: first ALS scan with at least 2 snow IMBs.
minReferenceBuoys=2;
refScan=NaN;
for k=1:numel(alsIdx)
    if nnz(isfinite(dailySnowCM(:,alsIdx(k))))>=minReferenceBuoys
        refScan=k; break
    end
end
assert(~isnan(refScan), ...
    'No ALS survey date has at least two included IMBs with snow depth.');
refDay=alsIdx(refScan); refDate=alsDates(refScan);
baseSnow=dailySnowCM(:,refDay);
baseIce=dailyIceCM(:,refDay);

pairedSnowChange=NaN(nDate,1); pairedN=zeros(nDate,1);
for k=refDay:nDate
    valid=isfinite(baseSnow) & isfinite(dailySnowCM(:,k));
    pairedN(k)=nnz(valid);
    if any(valid)
        pairedSnowChange(k)=mean(dailySnowCM(valid,k)-baseSnow(valid));
    end
end
smlgChangeCM=smlgDepthCM-smlgDepthCM(refDay);
carraChangeCM=100*(cumulativeMM-cumulativeMM(refDay))./rhoSnow;

% =========================================================
% Survey table, plus smoothing sensitivity
% =========================================================
fprintf('\nREFERENCE: ALS %d = %s; IMB snow n=%d; ice n=%d\n', ...
    refScan,datestr(refDate,'dd-mmm-yyyy'), ...
    nnz(isfinite(baseSnow)),nnz(isfinite(baseIce)));
fprintf('\nSMLG SMOOTHING SENSITIVITY, 5x5 SPATIAL MEAN\n');
fprintf('Window   ALS-reference snow (cm)   ALS15 snow (cm)   Net change (cm)   Median |daily diff| (cm)\n');
for q=1:numel(smoothingDays)
    x=modelSeries(:,q);
    dd=abs(diff(x)); dd=dd(isfinite(dd));
    fprintf('%3d d          %7.2f               %7.2f         %+7.2f              %6.3f\n', ...
        smoothingDays(q),x(refDay),x(alsIdx(end)), ...
        x(alsIdx(end))-x(refDay),median(dd));
end
fprintf('\nALS SCAN VALUES (IMB ensemble is stored smoothed product)\n');
fprintf('Scan  Date          IMB mean  IMB SD  IMB N  SMLG %2dd   Paired IMB change   Matched N\n',selectedDays);
for k=1:numel(alsDates)
    ix=alsIdx(k);
    fprintf('%3d   %s     %7.2f %7.2f    %3d   %7.2f         %+8.2f        %3d\n', ...
        k,datestr(alsDates(k),'dd-mmm-yyyy'), ...
        imbAtALS(k),imbStdAtALS(k),imbNatALS(k), ...
        smlgDepthCM(ix),pairedSnowChange(ix),pairedN(ix));
end
fprintf('\nNET CHANGE FROM ALS %d TO ALS 15\n',refScan);
fprintf('SMLG:    %+7.2f cm (%d d smoothing)\n',smlgChangeCM(alsIdx(end)),selectedDays);
fprintf('IMB:     %+7.2f cm (paired; n=%d)\n',pairedSnowChange(alsIdx(end)),pairedN(alsIdx(end)));
fprintf('CARRA2:  %+7.2f cm (potential snowfall equivalent)\n',carraChangeCM(alsIdx(end)));

% =========================================================
% Ice thickness vs snow accumulation: paired SAME buoy
% =========================================================
% Primary analysis uses individually matched buoys on common
% ALS reference and endpoint. Neither population changes nor
% repeated time points inflate n. Ice thickness at the START
% and ice growth over the interval are tested separately.
% The correlations describe association, not causality.
validAtStart=isfinite(baseSnow) & isfinite(baseIce);
endDay=alsIdx(end);
validAtEnd=isfinite(dailySnowCM(:,endDay)) & ...
    isfinite(dailyIceCM(:,endDay));
validBoth=validAtStart & validAtEnd;
initialIce=baseIce(validBoth);
iceChange=dailyIceCM(validBoth,endDay)-baseIce(validBoth);
snowChange=dailySnowCM(validBoth,endDay)-baseSnow(validBoth);
matchedLabels=labels(validBoth);

fprintf('\nICE THICKNESS VS PAIRED SNOW ACCUMULATION\n');
fprintf('Reference %s -> %s; common snow+ice buoys N=%d\n', ...
    datestr(refDate,'dd-mmm-yyyy'),datestr(alsDates(end),'dd-mmm-yyyy'),nnz(validBoth));
[rInitial,pInitial]=safeCorrelation(initialIce,snowChange);
[rGrowth,pGrowth]=safeCorrelation(iceChange,snowChange);
printCorrelation('Initial ice thickness vs snow change',rInitial,pInitial,nnz(validBoth));
printCorrelation('Ice thickness change vs snow change',rGrowth,pGrowth,nnz(validBoth));

fprintf('\nPER ALS SCAN: initial ice thickness and ice change vs snow accumulation\n');
fprintf('Scan  Date         N   r(initial ice,snow dH)  r(ice dH,snow dH)\n');
for k=refScan+1:numel(alsDates)
    ix=alsIdx(k);
    valid=isfinite(baseSnow)&isfinite(baseIce)& ...
        isfinite(dailySnowCM(:,ix))&isfinite(dailyIceCM(:,ix));
    dxSnow=dailySnowCM(valid,ix)-baseSnow(valid);
    dxIce=dailyIceCM(valid,ix)-baseIce(valid);
    [r1,~]=safeCorrelation(baseIce(valid),dxSnow);
    [r2,~]=safeCorrelation(dxIce,dxSnow);
    fprintf('%3d   %s   %3d         %+7.3f               %+7.3f\n', ...
        k,datestr(alsDates(k),'dd-mmm-yyyy'),nnz(valid),r1,r2);
end
if nnz(validBoth)<4
    fprintf('\nCAUTION: few buoys overlap both endpoints. Endpoint correlations are inconclusive.\n');
end

% =========================================================
% Diagnostic IMB figures omitted.

% =========================================================
% Local functions
% =========================================================
function [r,p]=safeCorrelation(x,y)
    ok=isfinite(x)&isfinite(y);
    x=x(ok); y=y(ok);
    r=NaN; p=NaN;
    if numel(x)<3 || numel(unique(x))<2 || numel(unique(y))<2
        return
    end
    [R,P]=corrcoef(x,y);
    r=R(1,2); p=P(1,2);
end

function printCorrelation(label,r,p,n)
    if isnan(r)
        fprintf('%s: insufficient variation / data (N=%d)\n',label,n);
    else
        fprintf('%s: r=%.3f, p=%.3g, N=%d\n',label,r,p,n);
    end
end

function addALSmarks(alsDates,scanColor,endpointColor)
    for k=2:numel(alsDates)-1
        xline(alsDates(k),':','Color',scanColor, ...
            'LineWidth',0.9,'HandleVisibility','off');
    end
    xline(alsDates(1),'--','Color',endpointColor, ...
        'LineWidth',1.1,'HandleVisibility','off');
    xline(alsDates(end),'--','Color',endpointColor, ...
        'LineWidth',1.1,'HandleVisibility','off');
end

function t=readIMBTime(file,name)
    units=char(ncreadatt(file,name,'units'));
    token=regexp(strtrim(units), ...
        '^(days?|hours?|seconds?)\s+since\s+(.+)$','tokens','once');
    assert(~isempty(token),'Unsupported IMB time units: %s',units);
    txt=strrep(strtrim(token{2}),'T',' ');
    txt=strtrim(regexprep(txt,'\s*(UTC|Z)$',''));
    if numel(txt)==10
        origin=datetime(txt,'InputFormat','yyyy-MM-dd','TimeZone','UTC');
    else
        try
            origin=datetime(txt,'InputFormat','yyyy-MM-dd HH:mm:ss', ...
                'TimeZone','UTC');
        catch
            origin=datetime(txt,'InputFormat','yyyy-MM-dd HH:mm:ss.SSS', ...
                'TimeZone','UTC');
        end
    end
    x=double(ncread(file,name));
    if startsWith(token{1},'day')
        dt=days(x);
    elseif startsWith(token{1},'hour')
        dt=hours(x);
    else
        dt=seconds(x);
    end
    t=origin+dt(:);
end

function hs=extractSnowModel(ncFile,dates,lat,lon,gridHalf)
    assert(isfile(ncFile),'SnowModel-LG NetCDF missing: %s',ncFile);
    x=double(ncread(ncFile,'x')); x=x(:);
    y=double(ncread(ncFile,'y')); y=y(:);
    crs=projcrs(3408);
    [xp,yp]=projfwd(crs,lat,lon);
    rawTime=double(ncread(ncFile,'time'));
    units=ncreadatt(ncFile,'time','units');
    modelTime=dateshift(decodeNCTime(rawTime,units),'start','day');
    modelTime=modelTime(:);
    hs=NaN(numel(dates),1);
    for k=1:numel(dates)
        if ~isfinite(xp(k)) || ~isfinite(yp(k)), continue, end
        it=find(modelTime==dates(k),1);
        if isempty(it), continue, end
        [~,ix0]=min(abs(x-xp(k)));
        [~,iy0]=min(abs(y-yp(k)));
        ix=max(1,ix0-gridHalf):min(numel(x),ix0+gridHalf);
        iy=max(1,iy0-gridHalf):min(numel(y),iy0+gridHalf);
        A=double(ncread(ncFile,'snod', ...
            [ix(1),iy(1),it],[numel(ix),numel(iy),1]));
        A(A<=-9990 | A<0)=NaN;
        hs(k)=mean(A(:),'omitnan');
    end
    fprintf('Valid raw 5x5 SnowModel-LG days: %d / %d\n', ...
        nnz(isfinite(hs)),numel(hs));
end

function t=decodeNCTime(raw,units)
    units=char(units);
    tok=regexp(units, ...
        '(\w+)\s+since\s+(\d{1,4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{1,2}):(\d{1,2}))?', ...
        'tokens','once');
    if isempty(tok), error('Unsupported time units: %s',units), end
    yr=str2double(tok{2}); mo=str2double(tok{3}); dy=str2double(tok{4});
    hr=0; mi=0; ss=0;
    if numel(tok)>=7 && ~isempty(tok{5})
        hr=str2double(tok{5}); mi=str2double(tok{6}); ss=str2double(tok{7});
    end
    origin=datetime(yr,mo,dy,hr,mi,ss,'TimeZone','UTC');
    switch lower(tok{1})
        case {'day','days'}, t=origin+days(raw);
        case {'hour','hours'}, t=origin+hours(raw);
        case {'minute','minutes'}, t=origin+minutes(raw);
        case {'second','seconds'}, t=origin+seconds(raw);
        otherwise, error('Unsupported time unit: %s',units)
    end
end
