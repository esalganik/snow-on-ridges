function e02_prepare_UMDRDA_snow_context()
% DIAGNOSTIC_UMDRDA_IMPORT_SMLG
% Sample daily SnowModel-LG (MERRA2 and ERA5) on the UMD-RDA 25-km
% cell centers; average all available daily depths within each calendar
% month; retain values ONLY in cells with valid simultaneous D/H/W ridges.
% Also sample original year-specific MONTHLY KuLa depth at those same centers.
% KuLa is not interpolated in time or replaced by a climatology.
%
% Install: <project>/scripts/
% First run: e01_prepare_UMDRDA_geometry (cached).
% Inputs:
%   <project>/processed/UMDRDA_T60_geometry.mat
%   <project>/data/SnowModel-LG/ (earlier model files, if present)
%   or an external directory selected in externalSMLGDir (optional).
%   <project>/data/uit_cs2-is2-ak_snow_depth_25km_v3.nc (KuLa)
% Output (new):
%   <project>/processed/UMDRDA_T60_SMLG_monthly.mat
%
% Important: UMD-RDA and SM-LG use DIFFERENT projections. Geographical
% UMD-RDA cell centers are projected into SM-LG EPSG:3408, then sampled
% at the NEAREST model grid cell. This is NOT area-weighted regridding.
% A calendar-month mean of daily modeled snow depth is NOT accumulation.
% Only months fully covered by available daily dates are accepted.
% Daily overlaps across files are resolved with last-listed-file priority.
% KuLa nearest valid source pixel is accepted only within 40 km.
% KuLa sampling requires the Statistics and Machine Learning Toolbox (knnsearch).

% ----------------------------- SETTINGS ---------------------------------
overwriteCache = false; % Reuse processed cache; set true to force rebuild
models = {'MERRA2','ERA5'};
externalSMLGDir = ''; % OPTIONAL: full path to external SnowModel-LG directory
maxKuLaDistanceKm = 40; % avoid filling geographic gaps with distant cells
% ------------------------------------------------------------------------
P = project_paths();
root = P.root;
processed = P.processed;
geometryFile = fullfile(processed,'UMDRDA_T60_geometry.mat');
outFile = fullfile(processed,'UMDRDA_T60_SMLG_monthly.mat');
tmpFile = fullfile(processed,'UMDRDA_T60_SMLG_monthly.partial.mat');
assert(isfile(geometryFile),'Missing geometry cache: %s\nRun e01_prepare_UMDRDA_geometry first.',geometryFile);
if isfile(outFile) && ~overwriteCache
    fprintf('SnowModel-LG cache exists (not overwritten): %s\n',outFile);
    return
end
if ~isfolder(processed), mkdir(processed); end
% Previous failures can leave a .partial.mat file. It is disposable: the
% completed cache is a separate file and is never touched until success.
if isfile(tmpFile)
    fprintf('Removing incomplete output from a previous run: %s\n',tmpFile);
    [removed,msg] = deletePartialFile(tmpFile);
    assert(removed,'Cannot remove abandoned partial output: %s',msg);
end
% Remove incomplete output automatically if ANY later step fails.
cleanupPartial = onCleanup(@() deletePartialFile(tmpFile));

G = matfile(geometryFile);
info = whos(G,'D');
assert(numel(info)==1 && numel(info.size)==3,'Invalid UMD-RDA cache: D missing.');
nx = info.size(1); ny = info.size(2); nt = info.size(3);
t = G.t; t = t(:);
codes = G.codes; codes = codes(:);
latitude = double(G.latitude);
longitude = double(G.longitude);
assert(isequal(size(latitude),[nx ny]) && isequal(size(longitude),[nx ny]) && numel(t)==nt, ...
    'UMD-RDA geometry dimensions disagree.');

Metadata = struct('description','Monthly SnowModel-LG and KuLa depth on observed UMD-RDA joint D/H/W cells', ...
    'geometryFile',geometryFile,'models',{models},'sampling','Nearest SM-LG EPSG:3408 cell to UMD-RDA geographic cell center', ...
    'temporalMean','Arithmetic mean of every daily snow-depth field in complete calendar month', ...
    'units','m','missing','Months outside source coverage are NaN; SnowModel-LG months must be complete', ...
    'spatialStatistic','No Arctic-wide averaging here; plot script calculates monthly mean of jointly valid UMD-RDA cells');
% Initialize complete arrays with NaN before writing to disk.
SnowMERRA2 = nan(nx,ny,nt,'single');
SnowERA5   = nan(nx,ny,nt,'single');
SnowKuLa   = nan(nx,ny,nt,'single');

save(tmpFile,'Metadata','t','codes', ...
    'SnowMERRA2','SnowERA5','SnowKuLa','-v7.3');

clear SnowMERRA2 SnowERA5 SnowKuLa

O = matfile(tmpFile,'Writable',true);
O.daysMERRA2(nt,1) = uint16(0);
O.daysERA5(nt,1) = uint16(0);
O.monthsKuLa(nt,1) = uint8(0);

% Map projected centers once for both input model grids (validate per file).
crs = projcrs(3408);
[xTarget,yTarget] = projfwd(crs,latitude,longitude);
for m = 1:numel(models)
    name = models{m};
    sourceFile = fullfile(root,'data','SnowModel-LG', ...
        sprintf('SM_snod_%s_01Aug1980-31Jul2021_v01.nc',name));
    % Historical files may live in the project's data directory or the
    % external datasets folder. Newer MERRA2 files are discovered there.
    candidates = {sourceFile};
    if ~isempty(externalSMLGDir)
        candidates{end+1} = fullfile(externalSMLGDir, ...
            sprintf('SM_snod_%s_01Aug1980-31Jul2021_v01.nc',name));
        if strcmp(name,'MERRA2')
            candidates = [candidates, { ...
                fullfile(externalSMLGDir,'SM_snod_MERRA2_ease_01Aug2021-31Jul2022.nc'), ...
                fullfile(externalSMLGDir,'SM_snod_MERRA2_ease_01Aug2022-31Jul2023.nc')}];
        end
    end
    sourcePaths = candidates(cellfun(@isfile,candidates));
    assert(~isempty(sourcePaths),'No SnowModel-LG files found for %s.',name);
    % Load only the time axis of each annual NetCDF; do not concatenate
    % daily 2-D arrays in memory.
    fileDates = cell(numel(sourcePaths),1);
    for f=1:numel(sourcePaths)
        tt = double(ncread(sourcePaths{f},'time'));
        units = ncreadatt(sourcePaths{f},'time','units');
        dt = dateshift(readNCTime(tt(:),units),'start','day');
        dt.TimeZone = '';
        fileDates{f} = dt;
    end
    % Duplicate daily dates can occur at annual boundaries or because
    % historic files exist in both project/data and external datasets.
    % Priority is the LAST listed file (newer annual files win), but each
    % calendar day is read only once. Report overlaps for diagnostics.
    allDates=vertcat(fileDates{:});
    nDuplicates=numel(allDates)-numel(unique(allDates));
    if nDuplicates>0
        warning('%s: %d duplicate daily date entries across input files. Last-listed file has priority.', ...
            name,nDuplicates);
    end
    for f=1:numel(sourcePaths)
        fprintf('%s input %d: %s to %s (%d dates)  %s\n',name,f, ...
            datestr(min(fileDates{f}),'yyyy-mm-dd'), ...
            datestr(max(fileDates{f}),'yyyy-mm-dd'),numel(fileDates{f}),sourcePaths{f});
        assert(numel(unique(fileDates{f}))==numel(fileDates{f}), ...
            'Duplicate days within a single SM-LG file: %s',sourcePaths{f});
    end
    x = double(ncread(sourcePaths{1},'x')); x=x(:);
    y = double(ncread(sourcePaths{1},'y')); y=y(:);
    for f=2:numel(sourcePaths)
        xf=double(ncread(sourcePaths{f},'x')); yf=double(ncread(sourcePaths{f},'y'));
        assert(isequal(x,xf(:)) && isequal(y,yf(:)), ...
            'SnowModel-LG spatial grid differs in %s; needs separate mapping.',sourcePaths{f});
    end
    assert(issorted(x,'ascend') || issorted(x,'descend'),'SM-LG x not monotonic.');
    assert(issorted(y,'ascend') || issorted(y,'descend'),'SM-LG y not monotonic.');

    % Nearest neighbor on a rectilinear grid, without out-of-domain extrapolation.
    ix = interp1(x,1:numel(x),xTarget(:),'nearest',NaN);
    iy = interp1(y,1:numel(y),yTarget(:),'nearest',NaN);
    spatialOK = isfinite(ix) & isfinite(iy) & isfinite(latitude(:));
    targetLinear = find(spatialOK);
    ix = ix(spatialOK); iy = iy(spatialOK);
    [uniqueModelCells,~,targetToUnique] = unique(sub2ind([numel(x) numel(y)],ix,iy));
    [uniqueIX,uniqueIY] = ind2sub([numel(x) numel(y)],uniqueModelCells);
    xStart=min(uniqueIX); xEnd=max(uniqueIX);
    yStart=min(uniqueIY); yEnd=max(uniqueIY);
    localIndex=sub2ind([xEnd-xStart+1,yEnd-yStart+1], ...
        uniqueIX-xStart+1,uniqueIY-yStart+1);
    fprintf('\n%s: %d UMD-RDA centers inside SM-LG grid; %d unique source cells.\n', ...
        name,numel(targetLinear),numel(uniqueModelCells));

    for k=1:nt
        monthStart = dateshift(t(k),'start','month');
        monthEnd = monthStart+calmonths(1);
        daysWanted = (monthStart:days(1):monthEnd-days(1))';
        % Resolve each day independently: monthly coverage may cross two
        % annual NetCDF files. Last-listed file wins for duplicated dates.
        dayFile=zeros(numel(daysWanted),1);
        dayPos=zeros(numel(daysWanted),1);
        for f=1:numel(sourcePaths)
            [present,idx]=ismember(daysWanted,fileDates{f});
            dayFile(present)=f;
            dayPos(present)=idx(present);
        end
        available=nnz(dayFile);
        if available<numel(daysWanted)
            fprintf('%s %s: unavailable/incomplete (%d/%d days)\n', ...
                name,datestr(monthStart,'yyyy-mm'),available,numel(daysWanted));
            continue
        end
        % Joint ridge footprint: valid D, H and W after the QC in the
        % existing prepare_UMDRDA_T60_geometry script (including counts).
        D=G.D(:,:,k); H=G.H(:,:,k); W=G.W(:,:,k);
        joint = isfinite(D) & isfinite(H) & isfinite(W);
        clear D H W
        sumUnique=zeros(numel(uniqueModelCells),1);
        nUnique=zeros(numel(uniqueModelCells),1,'uint16');
        for d=1:numel(daysWanted)
            sourceFile=sourcePaths{dayFile(d)};
            slab=double(ncread(sourceFile,'snod', ...
                [xStart yStart dayPos(d)],[xEnd-xStart+1 yEnd-yStart+1 1]));
            sampled=slab(localIndex);
            good=isfinite(sampled) & sampled>=0 & sampled>-9990;
            sumUnique(good)=sumUnique(good)+sampled(good);
            nUnique(good)=nUnique(good)+1;
        end
        meanUnique=nan(size(sumUnique));
        ok=nUnique==numel(daysWanted); % require complete daily model support per cell
        meanUnique(ok)=sumUnique(ok)./double(nUnique(ok));
        layer=nan(nx,ny,'single');
        layer(targetLinear)=single(meanUnique(targetToUnique));
        layer(~joint)=NaN;
        if m==1
            O.SnowMERRA2(:,:,k)=layer;
            O.daysMERRA2(k,1)=uint16(numel(daysWanted));
        else
            O.SnowERA5(:,:,k)=layer;
            O.daysERA5(k,1)=uint16(numel(daysWanted));
        end
        fprintf('%s %s: %d joint ridge cells, %d with model depth (%d days) [%s]\n', ...
            name,datestr(monthStart,'yyyy-mm'),nnz(joint),nnz(isfinite(layer)),numel(daysWanted),strjoin(sourcePaths(unique(dayFile)),'; '));
    end
end
% KuLa is an original monthly satellite product (not SnowModel-LG).
% Use its actual Year/Month coordinates; do not extend missing months.
kuCandidates = {fullfile(root,'data','uit_cs2-is2-ak_snow_depth_25km_v3.nc'), ...
    fullfile(root,'data','KuLa','uit_cs2-is2-ak_snow_depth_25km_v3.nc')};
if ~isempty(externalSMLGDir)
    kuCandidates{end+1} = fullfile(externalSMLGDir,'uit_cs2-is2-ak_snow_depth_25km_v3.nc');
    kuCandidates{end+1} = fullfile(fileparts(externalSMLGDir), ...
        'uit_cs2-is2-ak_snow_depth_25km_v3.nc');
end
found = find(cellfun(@isfile,kuCandidates),1);
assert(~isempty(found), ['KuLa file missing. Expected uit_cs2-is2-ak_snow_depth_25km_v3.nc ' ...
    'under <project>/data or the external datasets folder.']);
kuFile = kuCandidates{found};
kuInfo = ncinfo(kuFile);
kuNames = string({kuInfo.Variables.Name});
required = ["Year","Month","Latitude","Longitude","Snow_Depth_KuLa"];
assert(all(ismember(required,kuNames)),'KuLa input missing required variables.');
kuYear = double(ncread(kuFile,'Year')); kuYear=kuYear(:);
kuMonth = double(ncread(kuFile,'Month')); kuMonth=kuMonth(:);
assert(numel(kuYear)==numel(kuMonth) && ...
    all(isfinite(kuYear) & isfinite(kuMonth) & kuMonth>=1 & kuMonth<=12 & ...
        kuMonth==round(kuMonth)),'Invalid KuLa Year/Month arrays.');
kuCodes = kuYear*100 + kuMonth;
assert(numel(unique(kuCodes))==numel(kuCodes),'Duplicate KuLa month entries.');
kuLat = double(ncread(kuFile,'Latitude'));
kuLon = double(ncread(kuFile,'Longitude'));
assert(isequal(size(kuLat),size(kuLon)),'KuLa latitude and longitude differ in size.');
infoSnow = ncinfo(kuFile,'Snow_Depth_KuLa');
assert(numel(infoSnow.Size)==3 && isequal(infoSnow.Size(1:2),size(kuLat)) && ...
    infoSnow.Size(3)==numel(kuCodes),'Unexpected KuLa Snow_Depth_KuLa dimensions.');
kuLatTarget = latitude(:); kuLonTarget = longitude(:);
validTarget = isfinite(kuLatTarget) & abs(kuLatTarget)<=90 & isfinite(kuLonTarget);
[targetX,targetY,targetZ] = sph2cart(deg2rad(kuLonTarget(validTarget)), ...
    deg2rad(kuLatTarget(validTarget)),1);
xyzTarget = [targetX targetY targetZ];
targetIndices = find(validTarget);
for k = 1:nt
    code = year(t(k))*100 + month(t(k));
    src = find(kuCodes==code,1);
    if isempty(src)
        fprintf('KuLa %s: source month unavailable\n',datestr(t(k),'yyyy-mm'));
        continue;
    end
    field = double(ncread(kuFile,'Snow_Depth_KuLa',[1 1 src],[Inf Inf 1]));
    valid = isfinite(field) & field>=0 & field<=2 & ...
        isfinite(kuLat) & abs(kuLat)<=90 & isfinite(kuLon);
    if ~any(valid(:))
        fprintf('KuLa %s: no valid source pixels\n',datestr(t(k),'yyyy-mm'));
        continue;
    end
    [kuX,kuY,kuZ] = sph2cart(deg2rad(kuLon(valid)),deg2rad(kuLat(valid)),1);
    [nearest,chord] = knnsearch([kuX kuY kuZ],xyzTarget,'K',1);
    distanceKm = 6371.0088 * 2 * asin(min(1,chord/2));
    inRange = isfinite(distanceKm) & distanceKm<=maxKuLaDistanceKm;
    targetDepth = nan(numel(targetIndices),1);
    values = field(valid);
    targetDepth(inRange) = values(nearest(inRange));
    layer = nan(nx,ny,'single');
    layer(targetIndices) = single(targetDepth);
    D=G.D(:,:,k); H=G.H(:,:,k); W=G.W(:,:,k);
    joint = isfinite(D) & isfinite(H) & isfinite(W);
    layer(~joint) = NaN;
    O.SnowKuLa(:,:,k) = layer;
    O.monthsKuLa(k,1) = uint8(1);
    fprintf('KuLa %s: %d joint ridge cells, %d with satellite depth\n', ...
        datestr(t(k),'yyyy-mm'),nnz(joint),nnz(isfinite(layer)));
end
Metadata.kuLaSource = kuFile;
Metadata.kuLaSampling = sprintf('Nearest valid monthly satellite pixel within %.1f km; no temporal interpolation',maxKuLaDistanceKm);
O.Metadata = Metadata;
clear O G
% Replace the completed cache only after all source reads and writes finish.
% The onCleanup callback removes the temporary file on a failed move.
[ok,msg]=movefile(tmpFile,outFile,'f');
assert(ok,'Could not finalize output: %s',msg);
fprintf('\nSaved: %s\n',outFile);
end

function t=readNCTime(raw,units)
tok=regexp(char(units), ...
    '(\w+)\s+since\s+(\d{1,4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{1,2}):(\d{1,2}))?', ...
    'tokens','once');
assert(~isempty(tok),'Unsupported SM-LG time units: %s',char(units));
yr=str2double(tok{2}); mo=str2double(tok{3}); da=str2double(tok{4});
hh=0; mi=0; ss=0;
if numel(tok)>=7 && ~isempty(tok{5})
    hh=str2double(tok{5}); mi=str2double(tok{6}); ss=str2double(tok{7});
end
origin=datetime(yr,mo,da,hh,mi,ss,'TimeZone','UTC');
switch lower(tok{1})
    case {'day','days'}, t=origin+days(raw);
    case {'hour','hours'}, t=origin+hours(raw);
    case {'minute','minutes'}, t=origin+minutes(raw);
    case {'second','seconds'}, t=origin+seconds(raw);
    otherwise, error('Unsupported SM-LG time unit: %s',tok{1});
end
end

function [ok,msg] = deletePartialFile(file)
% Safe on both success (file has already been moved) and failed imports.
ok = true;
msg = '';
if ~isfile(file), return; end
[ok,msg] = deleteFileChecked(file);
if ~ok
    warning('UMDRDA:PartialCleanup','Could not delete partial cache %s: %s',file,msg);
end
end

function [ok,msg] = deleteFileChecked(file)
try
    delete(file);
    ok = ~isfile(file);
    if ok, msg = ''; else, msg = 'File still exists after delete.'; end
catch ME
    ok = false;
    msg = ME.message;
end
end
