% =========================================================
% A50 - A19 v6 FULL OCT-MAY COMPARISON + SMP, EXPLICIT IMB PROXY
%
% (a) Absolute snow depth: daily non-ridge IMB ensemble,
%     SnowModel-LG with MERRA2 and ERA5 forcing (5x5, 30-day).
% (b) Snow-depth CHANGE since 10 Oct 2019:
%     within-buoy 5-day chained mean (A18 method),
%     two SnowModel-LG forcings and KuLa. No strict subset.
% KuLa: ORIGINAL 2019-2020 monthly maps from Landy et al. (2026),
% sampled spatially along each month of the MOSAiC drift.
% No multi-year climatology, temporal interpolation, smoothing, or
% May extension. KuLa has seven monthly values (October-April).
%
% Shows all 15 REGIONAL ALS scan dates (Oct 2019-May 2020).
% ALS 1 (02 Oct) has no non-ridge IMBs; reference 10 Oct.
% A19 reference and time span remain UNCHANGED.
% SMP site-relative change begins at 22 Nov. For panel (b) ONLY, the
% period 10 Oct - 22 Nov uses the IMB paired-change curve as a dashed
% PROXY to connect the SMP series with the original A19 reference.
% From 22 Nov onward the SMP site-relative change is plotted solid
% wherever at least four sites support it. Post-support tail held dashed.
% Panel (a) remains the actual SMP site-balanced depth; no IMB proxy.
% IMB original values are retained; Gaussian display smoothing only.
% Both forcings are temporally smoothed ONCE from raw daily
% 5x5 model depth; existing A13/A14 caches are reused.
%
% Non-ridge IMBs = documented level sites + SIMBA sites whose
% reported deployment thickness is <2 m (assumption).
% Confirmed ridge / deformed sites are excluded.
% DTC12, DTC22 and DTC26 are CONFIRMED ridge sites.
% T79 is presumed deformed (~3m, user's classification).
%
% Save only the final figure as 300-dpi PNG.
% No NetCDF reprocessing when suitable caches are present.
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));
processedDir = fullfile(projectDir,'processed');
datasetDir = fullfile(projectDir,'data');

imbFile = fullfile(projectDir,'data','MOSAiC_IMB_extended_v1.nc');
imbCache = fullfile(processedDir,'A13_IMB_snow_ice_processed.mat');
carraCache = fullfile(processedDir,'A12_CARRA2_MOSAiC_daily_processed.mat');
carraSource = fullfile(processedDir,'A8_CARRA2_MOSAiC_daily_precipitation.mat');
smlgCacheOld = fullfile(processedDir,'A13_MERRA2_SMLG_5x5_raw_processed.mat');
modelNames = {'MERRA2','ERA5'};
modelFiles = { ...
    fullfile(datasetDir,'SnowModel-LG','SM_snod_MERRA2_01Aug1980-31Jul2021_v01.nc'), ...
    fullfile(datasetDir,'SnowModel-LG','SM_snod_ERA5_01Aug1980-31Jul2021_v01.nc')};
kuLaFile = fullfile(datasetDir,'uit_cs2-is2-ak_snow_depth_25km_v3.nc');

if ~isfolder(processedDir),mkdir(processedDir);end

referenceDate = datetime(2019,10,10,'TimeZone','UTC');
lastALS = datetime(2020,5,10,'TimeZone','UTC');
firstDate = datetime(2019,8,1,'TimeZone','UTC');
lastDate = datetime(2020,5,31,'TimeZone','UTC');
modelDates = (firstDate:days(1):lastDate)';
studyDates = (referenceDate:days(1):lastALS)';
alsDates = datetime([ ...
    "2019-10-02";"2019-10-20";"2019-12-24";"2019-12-25"; ...
    "2020-01-07";"2020-01-21";"2020-01-28";"2020-02-04"; ...
    "2020-02-12";"2020-02-17";"2020-02-27";"2020-03-21"; ...
    "2020-04-08";"2020-04-23";"2020-05-10"], ...
    'InputFormat','yyyy-MM-dd','TimeZone','UTC');

modelGridHalf = 2;    % 5x5 model grid cells
modelSmoothDays = 30;
imbStepDays = 5;
minPairedBuoys = 5; % primary robust threshold from reference-date sensitivity test
minPairedLOBO = 3; % match earlier LOBO sensitivity test after removing a buoy

% Display-only Gaussian smoothing. Original science calculations unchanged.
% Compared with A47: less smoothing for the IMBs and more for SMP.
% Each series retains its observed support, endpoints and internal gaps.
smoothingStyle = 'moderate';   % 'moderate' (recommended) or 'strong'
switch lower(smoothingStyle)
    case 'moderate'
        sigmaIMBabs = 4; sigmaIMBchange = 4;
        sigmaSMP = 10; sigmaSMLG = 4;
    case 'strong'
        sigmaIMBabs = 6; sigmaIMBchange = 6;
        sigmaSMP = 13; sigmaSMLG = 6;
    otherwise
        error('Unknown smoothingStyle: %s', smoothingStyle);
end

% =========================================================
% Explicit deployment classification; never classify a
% confirmed ridge as level solely from its ice thickness.
% =========================================================
ridgeIDs = ["DTC11","DTC12","DTC15","DTC22","DTC24", ...
            "DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
verifiedLevelIDs = ["DTC08","DTC09","DTC10","DTC20", ...
                    "DTC33","DTC44","T63","T70"];
thicknessIDs = ["T62","T63","T64","T66","T70","T58","T67", ...
                "T74","T75","T76"];
thicknessM = [0.82,1.06,1.74,0.40,0.45,1.57,1.44, ...
              1.67,1.65,1.51];
presumedNonridgeIDs = thicknessIDs(thicknessM<2);

% =========================================================
% IMB observations, use already prepared A13 individual data.
% =========================================================
imbOK = false;
if isfile(imbCache)
    try
        B=load(imbCache,'imbTime','buoySnowCM','labels', ...
            'snowIncluded','sourceStamp');
        imbOK=all(isfield(B,{'imbTime','buoySnowCM', ...
            'labels','snowIncluded','sourceStamp'}));
        if imbOK && isfile(imbFile)
            fi=dir(imbFile);
            imbOK=fi.bytes==B.sourceStamp.bytes && ...
                abs(fi.datenum-B.sourceStamp.datenum)<1e-8;
        end
    catch
        imbOK=false;
    end
end
if imbOK
    time=B.imbTime(:);
    labels=string(B.labels(:));
    included=logical(B.snowIncluded(:));
    snowCM=double(B.buoySnowCM);
    fprintf('IMB: loaded A13 processed cache.\n');
else
    assert(isfile(imbFile),'IMB NetCDF missing: %s',imbFile);
    time=readIMBTime(imbFile,'time');
    labels=string(ncread(imbFile,'imb_lbl'));labels=labels(:);
    included=logical(ncread(imbFile,'snow_ensemble_included'));
    included=included(:);
    snowCM=100*reshape(double(ncread(imbFile,'snow_thick')), ...
        numel(labels),numel(time));
    fprintf('IMB: read original processed NetCDF.\n');
end
if isempty(time.TimeZone),time.TimeZone='UTC';end
assert(isequal(size(snowCM),[numel(labels),numel(time)]), ...
    'Unexpected IMB matrix dimensions.');
snowCM(~included,:)=NaN;
snowCM(~isfinite(snowCM) | snowCM<0)=NaN;

excluded = ismember(labels,[ridgeIDs,deformedIDs]);
primary = included & ismember(labels, ...
    [verifiedLevelIDs,presumedNonridgeIDs]) & ~excluded;

% Daily average of already-processed hourly IMB observations;
% no additional running-window smoothing.
dayOfObservation=dateshift(time,'start','day');
nb=numel(labels);nd=numel(studyDates);
daily=NaN(nb,nd);
for d=1:nd
    ix=dayOfObservation==studyDates(d);
    if any(ix),daily(:,d)=mean(snowCM(:,ix),2,'omitnan');end
end

% Absolute mean calculated at each date using CURRENT available IMBs.
% This is a different estimand than the chained changes below.
absPrimary=mean(daily(primary,:),1,'omitnan')';
absN=sum(isfinite(daily(primary,:)),1)';
absPrimary(absN==0)=NaN;

[k,dh,nPair,which]=pairedIncrements(daily,studyDates,imbStepDays,primary);
accum=chainIncrements(dh,nPair,minPairedBuoys);

% Diagnostic: IMB support for the October-April comparison
q = k(1:end-1) < datetime(2020,4,15,'TimeZone','UTC') ...
    & nPair >= minPairedBuoys;
usedIDs = unique(vertcat(which{q}));

fprintf('Selected non-ridge IMBs: %d\n',nnz(primary));
fprintf('Contributing IMBs (Oct-Apr): %d\n',numel(usedIDs));
fprintf('Paired IMBs per interval: %d-%d (mean %.1f)\n', ...
    min(nPair(q)),max(nPair(q)),mean(nPair(q)));
disp(labels(usedIDs));

% LOBO: variation in chained accumulation after excluding one IMB.
% Use >=3 pairs for sensitivity as in the reference-date test;
% requiring >=5 would invalidate early intervals after removal.
ids=find(primary);
lobo=NaN(numel(k),numel(ids));
for q=1:numel(ids)
    subset=primary;subset(ids(q))=false;
    [~,dq,nq]=pairedIncrements(daily,studyDates,imbStepDays,subset);
    lobo(:,q)=chainIncrements(dq,nq,minPairedLOBO);
end
lo=min(lobo,[],2,'omitnan');hi=max(lobo,[],2,'omitnan');
lo(sum(isfinite(lobo),2)==0)=NaN;
hi(sum(isfinite(lobo),2)==0)=NaN;

% =========================================================
% SnowModel-LG: both forcings, same moving 5x5 window and
% same 30-day running mean. Prefer A14 raw daily caches.
% =========================================================
modelSmoothAll=NaN(numel(modelDates),2);
for m=1:2
    cache14=fullfile(processedDir,sprintf( ...
        'A14_%s_SMLG_spatial_1_3_5_9_raw_processed.mat',modelNames{m}));
    modelRaw=[];
    if isfile(cache14)
        try
            S=load(cache14,'datesSaved','spatialWindowsSaved','modelRawSaved');
            win=double(S.spatialWindowsSaved(:));
            iw=find(win==5,1);
            if ~isempty(iw) && isequal(S.datesSaved(:),modelDates) && ...
                    size(S.modelRawSaved,1)==numel(modelDates)
                modelRaw=double(S.modelRawSaved(:,iw));
                fprintf('%s: loaded raw daily 5x5 series from A14 cache.\n',modelNames{m});
            end
        catch
            modelRaw=[];
        end
    end
    % Older MERRA2-only A13 cache is a compatible fallback.
    if isempty(modelRaw) && m==1 && isfile(smlgCacheOld)
        try
            S=load(smlgCacheOld,'dates','rawDepthCM','spatialHalfSaved');
            if isequal(S.dates(:),modelDates) && S.spatialHalfSaved==2
                modelRaw=double(S.rawDepthCM(:));
                fprintf('MERRA2: loaded raw daily 5x5 series from A13 cache.\n');
            end
        catch
            modelRaw=[];
        end
    end
    if isempty(modelRaw)
        % Reuse the floe trajectory for the SAME spatial averaging.
        fprintf('%s: 5x5 cache missing; extracting raw NetCDF.\n',modelNames{m});
        cOK=false;
        if isfile(carraCache)
            try
                C=load(carraCache,'dates','lat','lon');
                cOK=isequal(C.dates(:),modelDates) && ...
                    numel(C.lat)==numel(modelDates) && ...
                    numel(C.lon)==numel(modelDates);
            catch
                cOK=false;
            end
        end
        if cOK
            lat=C.lat(:);lon=C.lon(:);
        else
            assert(isfile(carraSource),'Missing trajectory: %s',carraSource);
            C=load(carraSource,'allDates','floeLat','floeLon');
            d=C.allDates(:);d.TimeZone='UTC';
            use=d>=firstDate & d<=lastDate;
            assert(isequal(d(use),modelDates),'Trajectory date mismatch.');
            lat=double(C.floeLat(use));lon=double(C.floeLon(use));
            lat=lat(:);lon=lon(:);
        end
        modelRaw=100*extractSnowModel(modelFiles{m},modelDates,lat,lon,modelGridHalf);
        fprintf('%s: finished raw 5x5 extraction.\n',modelNames{m});
    end
    modelSmoothAll(:,m)=movmean(modelRaw,modelSmoothDays, ...
        'omitnan','Endpoints','shrink');
end
modelStudy=modelSmoothAll(ismember(modelDates,studyDates),:);
modelRef=modelStudy(1,:);
modelChange=modelStudy-modelRef;
assert(all(isfinite(modelRef)) && all(isfinite(modelStudy(end,:))), ...
    'SnowModel-LG missing reference or final values.');

% =========================================================
% KuLa: original October 2019 - April 2020 monthly satellite maps.
% Exactly the GaussMonth method verified by A99 diagnostic:
% each month is sampled at daily MOSAiC positions WITHIN that month;
% each GPS sample uses a 40-km Gaussian weighting of valid grid cells
% within 110 km, and those position samples are averaged.
% NO averaging across source years, NO temporal interpolation,
% NO temporal smoothing, and NO extrapolated/held May values.
% The 15th of each month is a display anchor, not a daily retrieval.
% =========================================================
assert(isfile(kuLaFile),'KuLa NetCDF missing: %s',kuLaFile);
kuInfo=ncinfo(kuLaFile);
kuNames=string({kuInfo.Variables.Name});
kuRequired=["Year","Month","Latitude","Longitude","Snow_Depth_KuLa"];
assert(all(ismember(kuRequired,kuNames)), ...
    'Missing KuLa variable(s): %s', ...
    strjoin(kuRequired(~ismember(kuRequired,kuNames)),', '));
kuYear=double(ncread(kuLaFile,'Year')); kuYear=kuYear(:);
kuMonth=double(ncread(kuLaFile,'Month')); kuMonth=kuMonth(:);
assert(numel(kuYear)==numel(kuMonth) && ...
    all(isfinite(kuYear) & isfinite(kuMonth) & ...
        kuMonth>=1 & kuMonth<=12), 'Invalid KuLa Year/Month metadata.');
assert(numel(unique(kuYear*100+kuMonth))==numel(kuYear), ...
    'Duplicate Year/Month fields in KuLa source.');
kuLat=double(ncread(kuLaFile,'Latitude'));
kuLon=double(ncread(kuLaFile,'Longitude'));
assert(isequal(size(kuLat),size(kuLon)), ...
    'KuLa coordinate arrays differ in size.');

% Use the same original MOSAiC GPS trajectory as SnowModel-LG.
trajOK=false;
if isfile(carraCache)
    try
        C=load(carraCache,'dates','lat','lon');
        trajOK=isequal(C.dates(:),modelDates) && ...
            numel(C.lat)==numel(modelDates) && ...
            numel(C.lon)==numel(modelDates);
    catch
        trajOK=false;
    end
end
if trajOK
    driftLat=double(C.lat(:));driftLon=double(C.lon(:));
else
    assert(isfile(carraSource),'Missing MOSAiC GPS trajectory: %s',carraSource);
    C=load(carraSource,'allDates','floeLat','floeLon');
    d=C.allDates(:); d.TimeZone='UTC';
    use=d>=firstDate & d<=lastDate;
    assert(isequal(d(use),modelDates),'MOSAiC trajectory dates mismatch.');
    driftLat=double(C.floeLat(use));
    driftLon=double(C.floeLon(use));
end
driftLat=driftLat(:);driftLon=driftLon(:);
assert(numel(driftLat)==numel(modelDates) && ...
    numel(driftLon)==numel(modelDates),'GPS trajectory length mismatch.');

kuSpatialSigmaKm=40;
kuMaxRadiusKm=110;
kuMonthStart=datetime(2019,10,1,'TimeZone','UTC');
kuMonthEnd=datetime(2020,4,1,'TimeZone','UTC');
kuMonthDates=(kuMonthStart:calmonths(1):kuMonthEnd)';
kuAnchorDates=kuMonthDates+caldays(14); % mid-month plotting labels
kuMonthlyCm=NaN(numel(kuMonthDates),1);
kuGPSdays=zeros(numel(kuMonthDates),1);
kuValidCells=zeros(numel(kuMonthDates),1);
for mm=1:numel(kuMonthDates)
    yy=year(kuMonthDates(mm)); mo=month(kuMonthDates(mm));
    src=find(kuYear==yy & kuMonth==mo);
    assert(numel(src)==1, ...
        'KuLa source missing or duplicates %04d-%02d.',yy,mo);
    F=double(ncread(kuLaFile,'Snow_Depth_KuLa', ...
        [1 1 src],[Inf Inf 1]));
    assert(isequal(size(F),size(kuLat)), ...
        'KuLa snow and coordinate grid shapes differ.');
    good=isfinite(F) & F>=0 & F<=2 & ...
        isfinite(kuLat) & isfinite(kuLon) & abs(kuLat)<=90;
    kuValidCells(mm)=nnz(good);
    assert(any(good(:)), 'No valid KuLa grid cells %04d-%02d.',yy,mo);
    [gx,gy,gz]=sph2cart(deg2rad(kuLon(good)), ...
        deg2rad(kuLat(good)),1);
    unitGrid=[gx gy gz];
    depthCm=100*F(good);
    use=find(year(modelDates)==yy & month(modelDates)==mo & ...
        isfinite(driftLat) & isfinite(driftLon) & abs(driftLat)<=90);
    assert(~isempty(use), 'No valid MOSAiC GPS positions %04d-%02d.',yy,mo);
    samples=NaN(numel(use),1);
    for jj=1:numel(use)
        kGPS=use(jj);
        [xp,yp,zp]=sph2cart(deg2rad(driftLon(kGPS)), ...
            deg2rad(driftLat(kGPS)),1);
        chord=sqrt((unitGrid(:,1)-xp).^2 + ...
            (unitGrid(:,2)-yp).^2 + (unitGrid(:,3)-zp).^2);
        distKm=6371.0088*2*asin(min(1,chord/2));
        weights=exp(-0.5*(distKm/kuSpatialSigmaKm).^2);
        weights(distKm>kuMaxRadiusKm)=0;
        if sum(weights)>0
            samples(jj)=sum(weights.*depthCm)/sum(weights);
        end
    end
    kuGPSdays(mm)=nnz(isfinite(samples));
    assert(kuGPSdays(mm)>0, ...
        'No KuLa satellite coverage at MOSAiC GPS locations %04d-%02d.',yy,mo);
    kuMonthlyCm(mm)=mean(samples,'omitnan');
end

% Backward-compatible daily-grid cache: ONLY actual monthly anchors
% have numerical values; other dates and all of May remain NaN.
kuStudy=NaN(numel(studyDates),1);
[isAnchor,idxAnchor]=ismember(kuAnchorDates,studyDates);
assert(all(isAnchor),'KuLa month anchors outside study dates.');
kuStudy(idxAnchor)=kuMonthlyCm;
kuEstimatedStudy=false(numel(studyDates),1);
kuMonthlyChangeCm=kuMonthlyCm-kuMonthlyCm(1);
kuChange=NaN(size(kuStudy));
kuChange(idxAnchor)=kuMonthlyChangeCm;
kuRef=kuMonthlyCm(1); % October MONTH, not the precise 10 October day
fprintf('KuLa: original year-specific source fields, monthly MOSAiC drift samples.\n');
fprintf('Month        GPS days    Valid cells     Snow (cm)   Change since Oct (cm)\n');
for mm=1:numel(kuMonthDates)
    fprintf('%04d-%02d      %3d       %7d        %8.2f       %+8.2f\n', ...
        year(kuMonthDates(mm)),month(kuMonthDates(mm)), ...
        kuGPSdays(mm),kuValidCells(mm),kuMonthlyCm(mm),kuMonthlyChangeCm(mm));
end
fprintf('KuLa Oct-to-Apr change: %+.2f cm (monthly maps; NOT exact 10 Oct-15 Apr).\n', ...
    kuMonthlyChangeCm(end));
fprintf('KuLa unavailable after April 2020; May remains missing.\n');

% =========================================================
% Compact comparison at matching ALS survey dates.
% =========================================================


% =========================================================
% SMP: original A40 site processing, no raw SMP force profiles.
% Entirely separate from original A19 IMB and KuLa engines.
% =========================================================
smpFiles={fullfile(projectDir,'data','SnowMicroPen_MOSAiC.tab')};
sourceFile='';
for ii=1:numel(smpFiles)
    if isfile(smpFiles{ii}),sourceFile=smpFiles{ii};break;end
end
assert(~isempty(sourceFile),'SMP file missing from project data folder.');
mainBandwidthDays=21;
maxSupportDays=21;          % HARD max distance to a measured site-day
minSites=3;
minDatesPerSite=5;
minDateSpanDays=45;
minEventsLocal=1;
studyStart=datetime(2019,10,1);   % SMP dates parsed without timezone
studyEnd=datetime(2020,5,10);
smpReferenceDate=datetime(2019,11,22);
coreSites=["snow1-A1","snow1-A3","snow1-A5", ...
           "snow2-A2","snow2-A8","snow3-A6"];

% Find actual tabular header (metadata preamble length is variable).
fid=fopen(sourceFile,'rt');
if fid<0, error('Cannot open %s',sourceFile); end
headerLine=NaN; lineNumber=0;
while true
    s=fgetl(fid);
    if ~ischar(s),break;end
    lineNumber=lineNumber+1;
    if startsWith(s,sprintf('Event\tDate/Time\t'))
        headerLine=lineNumber; break
    end
end
fclose(fid);
if isnan(headerLine), error('Event/Date/Time header not found.'); end

T=readtable(sourceFile,'FileType','text','Delimiter','\t', ...
    'NumHeaderLines',headerLine-1,'VariableNamingRule','preserve');
required={'Event','Date/Time','Location','Snow h [m]'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Missing columns. Found: %s',strjoin(T.Properties.VariableNames,', '));

Event=strtrim(string(T.('Event')));
Location=strtrim(string(T.('Location')));
Time=datetime(string(T.('Date/Time')), ...
    'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
SnowCm=double(T.('Snow h [m]'))*100;
valid=~isnat(Time)&isfinite(SnowCm)&SnowCm>=0 & ...
    Time>=studyStart & Time<studyEnd+days(1);
Event=Event(valid); Location=Location(valid);
Time=Time(valid); SnowCm=SnowCm(valid);
Date=dateshift(Time,'start','day');

% Explicit, auditable exclusions: only exact core names are admitted.
isCore=ismember(lower(Location),lower(coreSites));
loc=lower(Location);
isRidge=~cellfun('isempty',regexp(cellstr(loc),'^(fr|dr)(-|$)','once'));
isRS=~cellfun('isempty',regexp(cellstr(loc),'^rs([0-9]|-|$)','once')) | contains(loc,'-rs');
isLead=contains(loc,'lead'); isDune=contains(loc,'dune');
isTransect=contains(loc,'transect');
assert(~any(isCore & (isRidge|isRS|isLead|isDune|isTransect)), ...
    'Core snow-site list overlaps an explicitly excluded type.');

Raw=table(Event,Location,Date,SnowCm);
% First collapse multiple profiles within a single event/day/location.
[G1,e1,l1,d1]=findgroups(Raw.Event,Raw.Location,Raw.Date);
eMean=splitapply(@mean,Raw.SnowCm,G1);
eN=splitapply(@numel,Raw.SnowCm,G1);
Events=table(e1,l1,d1,eMean,eN, ...
    'VariableNames',{'Event','Location','Date','SnowCm','Nprofiles'});
Events=Events(ismember(lower(Events.Location),lower(coreSites)),:);

% Collapse multiple events on a site/day with equal event weight.
[G2,l2,d2]=findgroups(Events.Location,Events.Date);
dMean=splitapply(@mean,Events.SnowCm,G2);
dMedian=splitapply(@median,Events.SnowCm,G2);
dN=splitapply(@numel,Events.SnowCm,G2);
SiteDay=table(l2,d2,dMean,dMedian,dN, ...
    'VariableNames',{'Location','Date','MeanCm','MedianCm','Nevents'});

% Restrict to longitudinally useful sites, rather than briefly visited
% locations. For this dataset the core six should generally qualify.
siteOK=false(size(coreSites));
siteDates=zeros(size(coreSites)); siteSpan=zeros(size(coreSites));
siteProfiles=zeros(size(coreSites));
for s=1:numel(coreSites)
    q=strcmpi(SiteDay.Location,coreSites(s));
    siteDates(s)=sum(q);
    if any(q),siteSpan(s)=days(max(SiteDay.Date(q))-min(SiteDay.Date(q)));end
    siteOK(s)=siteDates(s)>=minDatesPerSite && ...
              siteSpan(s)>=minDateSpanDays;
    siteProfiles(s)=sum(strcmpi(Location,coreSites(s)));
end
selectedSites=coreSites(siteOK);
if numel(selectedSites)<minSites
    error('Only %d qualifying sites; minSites=%d.',numel(selectedSites),minSites);
end
SiteDay=SiteDay(ismember(lower(SiteDay.Location),lower(selectedSites)),:);
Events=Events(ismember(lower(Events.Location),lower(selectedSites)),:);


% ================================================================
% Strictly supported DAILY site-specific local Gaussian estimates.
% Each site/day gets one value irrespective of how many SMP profiles.
% A site is supported ONLY when >=1 measured site-day within +/-21 d.
% No support from a site beyond that threshold; missing remains NaN.
% ================================================================
dailyDate=(studyStart:days(1):studyEnd)';
dailyX=datenum(dailyDate);
nDay=numel(dailyDate); nSite=numel(selectedSites);
siteValues=NaN(nDay,nSite);
nearestObservationDays=NaN(nDay,nSite);
localObsCount=zeros(nDay,nSite);
for s=1:nSite
    q=strcmpi(SiteDay.Location,selectedSites(s));
    x=datenum(SiteDay.Date(q));
    y=SiteDay.MeanCm(q);
    for t=1:nDay
        dist=abs(x-dailyX(t));
        nearestObservationDays(t,s)=min(dist);
        use=dist<=maxSupportDays;
        localObsCount(t,s)=sum(use);
        if sum(use)<minEventsLocal,continue;end
        w=exp(-0.5*(dist(use)/mainBandwidthDays).^2);
        siteValues(t,s)=sum(w.*y(use))/sum(w);
    end
end


% ================================================================
% A40. Common-date SITE-RELATIVE changes.
%
% We MUST subtract the Nov 22 value of EACH site separately before
% averaging changes. Subtracting the mean-of-available-sites curve at
% Nov 22 would introduce site-composition effects.
%
% A baseline is eligible only if site observations were available within
% +/-maxSupportDays of referenceDate. No new site may enter the change
% curve without a baseline; each valid site has equal weight.
% ================================================================
refIndex=find(dailyDate==smpReferenceDate,1);
assert(~isempty(refIndex),'Reference day is outside requested dates.');
refBySite=siteValues(refIndex,:);
isRefSite=isfinite(refBySite);
if sum(isRefSite)<minSites
    error('Reference has only %d supported sites; need >=%d. Choose later baseline.', ...
        sum(isRefSite),minSites);
end

siteChange=siteValues-repmat(refBySite,nDay,1);
siteChange(:,~isRefSite)=NaN;
absSupport=sum(isfinite(siteValues),2);
changeSupport=sum(isfinite(siteChange),2);
absoluteCm=mean(siteValues,2,'omitnan');
absoluteCm(absSupport<minSites)=NaN;
changeCm=mean(siteChange,2,'omitnan');
changeCm(changeSupport<minSites)=NaN;

% A fixed set of available-in-reference sites supplies the change curve,
% even when some of these sites no longer have measurements in spring.
% Both support counts are retained for interpretation.



% =========================================================
% A43: A19 reference date is kept; SMP is independently aligned.
% are retained. KuLa is represented by the original monthly maps only.
% =========================================================
smpDateUTC=dailyDate; smpDateUTC.TimeZone='UTC';
[isStudySMP,ixSMP]=ismember(studyDates,smpDateUTC);
assert(all(isStudySMP),'SMP calendar does not cover study dates.');
smpAbsolute=absoluteCm(ixSMP);
smpChange=changeCm(ixSMP);
smpN=changeSupport(ixSMP);

% The first site was observed 25 October, and the third first appeared
% 4 November. Do not show a SMP line before THREE sites have actually
% been visited, even if a Gaussian window includes future observations.
firstMeasured=NaT(numel(selectedSites),1);
for q=1:numel(selectedSites)
    z=strcmpi(SiteDay.Location,selectedSites(q));
    firstMeasured(q)=min(SiteDay.Date(z));
end
firstMeasured=sort(firstMeasured);
firstThreeDate=firstMeasured(min(3,numel(firstMeasured)));
smpDatePlain=studyDates;smpDatePlain.TimeZone='';
noEarlySMP=smpDatePlain<firstThreeDate;
smpAbsolute(noEarlySMP)=NaN;
smpChange(noEarlySMP)=NaN;
smpN(noEarlySMP)=0;

% SMP change is measured relative to 22 November, NOT 10 October.
% The IMB history from 10 Oct to 22 Nov is an explicitly marked PROXY
% in panel (b), not SMP-derived snow-depth change. The subsequent SMP
% change is shifted by the IMB value at 22 Nov to share a common axis.
% Original, UNSMOOTHED paired-IMB accumulation provides this offset.
smpAnchorOnA19=interp1(datenum(k),accum,datenum( ...
    datetime(2019,11,22,'TimeZone','UTC')),'linear',NaN);
assert(isfinite(smpAnchorOnA19),'No IMB change available for SMP alignment.');
smpChangeAligned=smpChange+smpAnchorOnA19;

% DISPLAY ONLY: Gaussian smoothing instead of consecutive movmean windows.
% Smooth the five-day IMB chain AFTER interpolation to a daily curve;
% never change the actual within-buoy paired increments in 'accum'.
% The helper processes each contiguous valid segment separately, so
% missing observations stay missing and are not used across gaps.
imbAbsDisplay=gaussianObserved(absPrimary,sigmaIMBabs);
imbDailyOriginal=interp1(datenum(k),accum,datenum(studyDates),'linear',NaN);
for jj=1:numel(k)-1
    if ~isfinite(accum(jj)) || ~isfinite(accum(jj+1))
        q=studyDates>=k(jj)&studyDates<=k(jj+1);
        imbDailyOriginal(q)=NaN;
    end
end
imbChangeDisplay=gaussianObserved(imbDailyOriginal,sigmaIMBchange);
if isfinite(imbChangeDisplay(1))
    imbChangeDisplay=imbChangeDisplay-imbChangeDisplay(1);
end

% The SMP processing remains EXACTLY the A40 method; this extra
% Gaussian pass only softens site-composition steps in the DISPLAY.
smpAbsDisplay=gaussianObserved(smpAbsolute,sigmaSMP);
smpChangeDisplay=gaussianObserved(smpChangeAligned,sigmaSMP);
smpAnchorIndex=find(studyDates==datetime(2019,11,22,'TimeZone','UTC'),1);
assert(~isempty(smpAnchorIndex) && isfinite(imbChangeDisplay(smpAnchorIndex)), ...
    'IMB display has no value at the 22-Nov SMP reference.');
assert(isfinite(smpChangeDisplay(smpAnchorIndex)), ...
    'SMP display has no supported value at the 22-Nov reference.');
% Display-only adjustment to join the dashed IMB-derived proxy exactly
% to the solid SMP-derived curve. Scientific SMP/IMB series unchanged.
smpChangeDisplay=smpChangeDisplay + ...
    (imbChangeDisplay(smpAnchorIndex)-smpChangeDisplay(smpAnchorIndex));
smpAbsDisplay(~isfinite(smpAbsolute))=NaN;
smpChangeDisplay(~isfinite(smpChangeAligned))=NaN;
% Presentation policy: at least FOUR nearby measured sites for the
% solid SMP line. The final lower-support segment (only 3 sites) is
% held constant from the last four-site estimate and plotted dashed.
% Actual 3-site estimates are retained separately in Comparison.
lastStrongSMP=find(smpN>=4 & isfinite(smpAbsDisplay) & ...
    isfinite(smpChangeDisplay),1,'last');
assert(~isempty(lastStrongSMP),'No days with >=4 SMP sites.');
smpEstimatedStudy=false(size(smpN));
smpPresAbs=smpAbsDisplay;
smpPresChange=smpChangeDisplay;
% Do NOT insert values into intermediate unsupported dates.
smpPresAbs(smpN<4)=NaN;
smpPresChange(smpN<4)=NaN;
if lastStrongSMP<numel(smpN)
    finalTail=(lastStrongSMP+1):numel(smpN);
    smpPresAbs(finalTail)=smpAbsDisplay(lastStrongSMP);
    smpPresChange(finalTail)=smpChangeDisplay(lastStrongSMP);
    smpEstimatedStudy(finalTail)=true;
end

% KuLa is monthly. Non-anchor dates are NaN, including all of May.

Comparison=table(studyDates,smpAbsolute,smpChange,smpChangeAligned,smpN, ...
    absPrimary,absN,imbChangeDisplay,modelStudy(:,1),modelStudy(:,2), ...
    modelChange(:,1),modelChange(:,2),kuStudy,kuChange,kuEstimatedStudy, ...
    'VariableNames',{'Date','SMPcm','SMPchangeSince22NovCm','SMPchangeAligned10OctCm','SMPsites', ...
    'IMBcm','IMBbuoys','IMBpairedChangeDisplayCm', ...
    'MERRA2cm','ERA5cm','MERRA2changeCm','ERA5changeCm', ...
    'KuLacm','KuLachangeCm','KuLaExtrapolated'}); % retained for cache compatibility
IMBPaired=table(k,accum,[NaN;nPair], 'VariableNames', ...
    {'Date','OriginalA19PairedChangeCm','PairsToPreviousKnot'});

fprintf('\n========================================================\n');
fprintf('A50 - NON-RIDGE IMB + KuLa + SMP COMPARISON\n');
fprintf('========================================================\n');
fprintf('A19 reference: %s | end: %s\n',datestr(referenceDate),datestr(lastALS));
fprintf('SMP local reference 22-Nov; A19 IMB alignment +%.2f cm\n',smpAnchorOnA19);
fprintf('IMB selection: %d instruments (A19); >=%d paired per 5-day step\n', ...
    nnz(primary),minPairedBuoys);
fprintf('IMB valid paired steps: %d/%d; minimum N: %d\n', ...
    nnz(nPair>=minPairedBuoys),numel(nPair),min(nPair));
fprintf('SMP: %d candidate sites, support +/- %d d, >=%d sites\n', ...
    nSite,maxSupportDays,minSites);
fprintf('SMP valid daily estimates: %d/%d; first %s, last %s\n', ...
    nnz(isfinite(smpChange)),numel(studyDates), ...
    datestr(studyDates(find(isfinite(smpChange),1,'first'))), ...
    datestr(studyDates(find(isfinite(smpChange),1,'last'))));
fprintf('KuLa: seven original monthly values, Oct 2019 through Apr 2020; no May.\n');
fprintf('SMP: %d held-constant tail days after last >=4-site date %s (dashed)\n', ...
    nnz(smpEstimatedStudy),datestr(studyDates(lastStrongSMP)));
fprintf('SMP internal unsupported gaps stay empty; tail holds are NOT observations.\n');
fprintf('Date         SMP aligned (N) IMB dH   MERRA2 dH   ERA5 dH   KuLa dH\n');
checkDates=datetime(["2020-01-15";"2020-03-01";"2020-04-01"; ...
    "2020-04-26";"2020-05-10"],'InputFormat','yyyy-MM-dd','TimeZone','UTC');
for jj=1:numel(checkDates)
    id=find(studyDates==checkDates(jj),1);
    fprintf('%s   %6.2f (%d)    %+7.2f   %+7.2f     %+7.2f   %+7.2f\n', ...
        datestr(checkDates(jj),'dd-mmm-yyyy'),smpChangeAligned(id),smpN(id), ...
        imbChangeDisplay(id),modelChange(id,1),modelChange(id,2),kuChange(id));
end
fprintf('NaN in KuLa column = no monthly source value on that date.\n');
fprintf('The IMB report uses the UNSMOOTHED original A19 knot changes.\n');
fprintf('SMP change is site-relative, aligned at Nov-22 to the IMB.\n');
fprintf('SMP panel (b): 10 Oct-22 Nov dashed = IMB-derived PROXY, not SMP data.\n');
fprintf('From 22 Nov solid = SMP change; after support dashed = constant estimate.\n');
fprintf('No SMP values are shown before at least 3 sites have actual measurements.\n');
fprintf('Workspace: Comparison, IMBPaired, SiteDay.\n');

% ---------------------------------------------------------
% Display-only model smoothing; KuLa monthly values are NOT smoothed.
% ---------------------------------------------------------
modelPlotAll=NaN(size(modelSmoothAll));
for mm=1:2
    modelPlotAll(:,mm)=gaussianObserved(modelSmoothAll(:,mm),sigmaSMLG);
end
modelPlot=modelPlotAll(ismember(modelDates,studyDates),:);
modelChangePlot=modelPlot-modelPlot(1,:);
kuPlot=kuStudy;                 % sparse 15th-of-month values only
kuChangePlot=kuChange;         % relative to October monthly map
fprintf('Display Gaussian sigma (days): IMB %g/%g, SMP %g, SMLG %g; KuLa NONE\n', ...
    sigmaIMBabs,sigmaIMBchange,sigmaSMP,sigmaSMLG);

% =========================================================
% Export SnowFig for the final forcing figure (formerly A06).
% IMB, SMP and SMLG processing unchanged; KuLa now uses monthly sources.
% =========================================================
SnowFig = struct();

SnowFig.modelDates = modelDates(:);
SnowFig.studyDates = studyDates(:);

% SnowModel-LG
SnowFig.merraCm = modelPlotAll(:,1);
SnowFig.eraCm = modelPlotAll(:,2);

% Ice mass balance buoys
SnowFig.imbCm = imbAbsDisplay(:);

% SnowMicroPen
SnowFig.smpCm = smpPresAbs(:);
SnowFig.smpEstimated = smpEstimatedStudy(:);

% KuLa satellite snow depth
SnowFig.kulaCm = kuPlot(:);
SnowFig.kulaEstimated = kuEstimatedStudy(:); % all false; no extrapolation
SnowFig.kulaMonthlyDates = kuAnchorDates(:);
SnowFig.kulaMonthlyCm = kuMonthlyCm(:);
SnowFig.kulaMonthlyChangeCm = kuMonthlyChangeCm(:);
SnowFig.kulaMonthlyGPScount = kuGPSdays(:);
SnowFig.kulaSource = 'Landy et al. 2026, actual 2019-2020 monthly fields, spatial GaussMonth';

% ---------------------------------------------------------
% 3. Validate dimensions
% ---------------------------------------------------------

assert(numel(SnowFig.modelDates) == ...
    numel(SnowFig.merraCm), ...
    'MERRA2 length mismatch.');

assert(numel(SnowFig.modelDates) == ...
    numel(SnowFig.eraCm), ...
    'ERA5 length mismatch.');

n = numel(SnowFig.studyDates);

assert(numel(SnowFig.imbCm) == n, ...
    'IMB length mismatch.');
assert(numel(SnowFig.smpCm) == n, ...
    'SMP length mismatch.');
assert(numel(SnowFig.smpEstimated) == n, ...
    'SMP extension length mismatch.');
assert(numel(SnowFig.kulaCm) == n, ...
    'KuLa daily-grid length mismatch.');
assert(numel(SnowFig.kulaEstimated) == n, ...
    'KuLa monthly-flag length mismatch.');


outFile = fullfile(processedDir, ...
    'A53_snow_depth_for_environmental_figure.mat');
save(outFile,'SnowFig');
fprintf('Saved Fig1 snow-depth cache: %s\n',outFile);

% =========================================================
% Diagnostic snow-depth figure omitted.

% =========================================================
% Plotting helpers (only, never change original data)
% =========================================================
function y=gaussianObserved(x,sigmaDays)
    % Display-only, symmetric Gaussian smoothing for DAILY samples.
    % Each contiguous finite run is processed independently; no NaNs
    % are filled, no extension beyond measurements is created.
    % Gaussian weights are truncated at +/- 3*sigma.
    x=x(:);
    y=NaN(size(x));
    if sigmaDays<=0, y=x; return; end
    finite=isfinite(x);
    edges=diff([false;finite;false]);
    starts=find(edges==1); stops=find(edges==-1)-1;
    radius=max(1,ceil(3*sigmaDays));
    z=(-radius:radius)';
    weights=exp(-0.5*(z/sigmaDays).^2);
    for p=1:numel(starts)
        ix=starts(p):stops(p);
        v=x(ix);
        numer=conv(v,weights,'same');
        denom=conv(ones(size(v)),weights,'same');
        y(ix)=numer./denom;
    end
end

function y=localSmoothObserved(x,win)
    x=x(:);
    y=movmean(x,win,'omitnan','Endpoints','shrink');
    y(~isfinite(x))=NaN; % IMPORTANT: do not fill gaps
end
function h=plotSupport(ax,dates,y,n,color,lw)
    y=y(:);n=n(:);
    strong=y;strong(n<4)=NaN;
    weak=y;weak(n~=3)=NaN;
    h=plot(ax,dates,strong,'-','Color',color,'LineWidth',lw);
    plot(ax,dates,weak,'--','Color',color,'LineWidth',lw, ...
        'HandleVisibility','off');
end
function h=plotKuLa(ax,dates,y,isExtended,color,lw)
    y=y(:);isExtended=isExtended(:);
    base=y;base(isExtended)=NaN;
    ext=y;ext(~isExtended)=NaN;
    first=find(isExtended & isfinite(y),1);
    if ~isempty(first) && first>1 && isfinite(y(first-1))
        ext(first-1)=y(first-1);
    end
    h=plot(ax,dates,base,'-','Color',color,'LineWidth',lw);
    plot(ax,dates,ext,'--','Color',color,'LineWidth',lw, ...
        'HandleVisibility','off');
end
function s=ternaryText(flag,yes,no)
    if flag,s=yes;else,s=no;end
end

function result=labelList(items)
    items=string(items(:));
    if isempty(items)
        result='none';
    else
        result=char(strjoin(items,', '));
    end
end
function [knots,dh,nPair,who]=pairedIncrements(daily,dates,step,selection)
    knots=(dates(1):days(step):dates(end))';
    if knots(end)~=dates(end),knots=[knots;dates(end)];end
    [found,idx]=ismember(knots,dates);
    assert(all(found),'5-day knot dates missing.');
    dh=NaN(numel(knots)-1,1);
    nPair=zeros(numel(knots)-1,1);
    who=cell(numel(dh),1);
    for j=1:numel(dh)
        good=selection & isfinite(daily(:,idx(j))) & ...
            isfinite(daily(:,idx(j+1)));
        who{j}=find(good);
        nPair(j)=nnz(good);
        if nPair(j)>0
            dh(j)=mean(daily(good,idx(j+1))-daily(good,idx(j)));
        end
    end
end
function accum=chainIncrements(dh,nPair,minPairs)
    accum=NaN(numel(dh)+1,1);accum(1)=0;
    for j=1:numel(dh)
        if nPair(j)>=minPairs && isfinite(dh(j)) && isfinite(accum(j))
            accum(j+1)=accum(j)+dh(j);
        end
    end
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
    if startsWith(token{1},'day'),dt=days(x);
    elseif startsWith(token{1},'hour'),dt=hours(x);
    else,dt=seconds(x);end
    t=origin+dt(:);
end
function hs=extractSnowModel(ncFile,dates,lat,lon,gridHalf)
    assert(isfile(ncFile),'Missing SnowModel-LG input: %s',ncFile);
    x=double(ncread(ncFile,'x'));x=x(:);
    y=double(ncread(ncFile,'y'));y=y(:);
    crs=projcrs(3408);
    [xp,yp]=projfwd(crs,lat,lon);
    rawTime=double(ncread(ncFile,'time'));
    units=ncreadatt(ncFile,'time','units');
    modelTime=dateshift(decodeNCTime(rawTime,units),'start','day');
    modelTime=modelTime(:);
    hs=NaN(numel(dates),1);
    for i=1:numel(dates)
        if ~isfinite(xp(i))||~isfinite(yp(i)),continue,end
        it=find(modelTime==dates(i),1);
        if isempty(it),continue,end
        [~,ix]=min(abs(x-xp(i)));[~,iy]=min(abs(y-yp(i)));
        xx=max(1,ix-gridHalf):min(numel(x),ix+gridHalf);
        yy=max(1,iy-gridHalf):min(numel(y),iy+gridHalf);
        A=double(ncread(ncFile,'snod', ...
            [xx(1),yy(1),it],[numel(xx),numel(yy),1]));
        A(A<=-9990|A<0)=NaN;
        hs(i)=mean(A(:),'omitnan');
    end
end
function t=decodeNCTime(raw,units)
    tok=regexp(char(units), ...
        '(\w+)\s+since\s+(\d{1,4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{1,2}):(\d{1,2}))?', ...
        'tokens','once');
    assert(~isempty(tok),'Unsupported SnowModel-LG time units.');
    yy=str2double(tok{2});mm=str2double(tok{3});dd=str2double(tok{4});
    hh=0;mn=0;ss=0;
    if numel(tok)>=7 && ~isempty(tok{5})
        hh=str2double(tok{5});mn=str2double(tok{6});ss=str2double(tok{7});
    end
    origin=datetime(yy,mm,dd,hh,mn,ss,'TimeZone','UTC');
    switch lower(tok{1})
        case {'day','days'},t=origin+days(raw);
        case {'hour','hours'},t=origin+hours(raw);
        case {'minute','minutes'},t=origin+minutes(raw);
        case {'second','seconds'},t=origin+seconds(raw);
        otherwise,error('Unsupported SnowModel-LG time unit.');
    end
end
