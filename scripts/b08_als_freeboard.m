% =========================================================
% A59 - QC-FILTERED REGIONAL ALS SNOW-SURFACE FREEBOARD
%
% Figure 2 input: 15 colocated ALS surveys (Oct 2019 - May 2020).
% Uses only the ALS grids and the original regional QC polygons.
% No ridge statistics, SYI mask, ridge detection, or figures.
%
% Input paths are repository-relative and read-only:
%   processed/ALS_large_colocated/
%   inputs/ALS_regional_QC_masks.mat
%
% Output (generated separately from input data):
%   processed/A57_ALS_regional_freeboard_masked.mat
%
% ALS_colocated_*.mat files are ALREADY PROCESSED ALS grids,
% not the original ALS NetCDF files.
% =========================================================

projectDir = fileparts(fileparts(mfilename('fullpath')));

alsDir = fullfile(projectDir,'processed','ALS_large_colocated');
qcFile = fullfile(projectDir,'inputs','ALS_regional_QC_masks.mat');
processedDir = fullfile(projectDir,'processed');
outputFile = fullfile(processedDir,'A57_ALS_regional_freeboard_masked.mat');
blockRows = 256;

assert(isfolder(alsDir),'Missing ALS folder: %s',alsDir);
assert(isfile(qcFile),'Missing QC masks: %s',qcFile);

% Same 15 regional survey dates explicitly listed in original A12.
Date = datetime([ ...
    "2019-10-02"; "2019-10-20"; "2019-12-24"; "2019-12-25"; ...
    "2020-01-07"; "2020-01-21"; "2020-01-28"; ...
    "2020-02-04"; "2020-02-12"; "2020-02-17"; "2020-02-27"; ...
    "2020-03-21"; "2020-04-08"; "2020-04-23"; "2020-05-10"], ...
    'InputFormat','yyyy-MM-dd','TimeZone','UTC');
nScans = numel(Date);

Q = load(qcFile,'Masks');
assert(isfield(Q,'Masks'),'QC file lacks variable Masks.');
QCMasks = Q.Masks;
assert(isstruct(QCMasks),'Masks must be a structure array.');
assert(isempty(QCMasks) || all(isfield(QCMasks, ...
    {'Date','ALSFile','Polygons'})), 'Unexpected QC mask fields.');

% Identify scans by their stored survey dates, NOT by file number.
files = dir(fullfile(alsDir,'ALS_colocated_*.mat'));
assert(~isempty(files),'No ALS_colocated_*.mat files in %s',alsDir);
[~,order] = sort({files.name});
files = files(order);

selected = zeros(nScans,1);
for k = 1:numel(files)
    f = fullfile(files(k).folder,files(k).name);
    s = load(f,'scan_time');
    assert(isfield(s,'scan_time') && ~isempty(s.scan_time), ...
        'Missing scan_time in %s',f);
    t = s.scan_time(1);
    assert(isdatetime(t),'scan_time must be datetime in %s',f);
    t.TimeZone = 'UTC';
    hit = find(dateshift(t,'start','day')==Date);
    if ~isempty(hit)
        assert(numel(hit)==1 && selected(hit)==0, ...
            'Duplicate ALS survey for %s',datestr(Date(hit)));
        selected(hit) = k;
    end
end
assert(all(selected>0), ...
    'Missing one or more of the 15 ALS survey dates in %s',alsDir);

MeanAll_m = NaN(nScans,1);
StdAll_m = NaN(nScans,1);
AreaAll_km2 = NaN(nScans,1);
AreaBeforeMask_km2 = NaN(nScans,1);
QCMaskedArea_km2 = NaN(nScans,1);
PixelsAll = zeros(nScans,1);
NQCMaskPolygons = zeros(nScans,1);
ALSFile = strings(nScans,1);

fprintf('\nA59 - QC-FILTERED REGIONAL ALS FREEBOARD (%d SCANS)\n',nScans);

for is = 1:nScans
    file = files(selected(is));
    ALSFile(is) = string(file.name);
    filename = fullfile(file.folder,file.name);
    S = load(filename,'x_common','y_common','Zaligned','scan_time');
    % Preserve the original survey timestamp in the output table.
    scanDate = S.scan_time(1);
    scanDate.TimeZone = 'UTC';
    Date(is) = scanDate;

    assert(all(isfield(S,{'x_common','y_common','Zaligned'})), ...
        'Missing required ALS grid variables in %s',filename);
    x = double(S.x_common(:)');
    y = double(S.y_common(:));
    Z = S.Zaligned;
    assert(size(Z,1)==numel(y) && size(Z,2)==numel(x), ...
        'Grid dimensions disagree in %s',filename);
    assert(numel(x)>=2 && numel(y)>=2,'Too few grid coordinates.');
    pixelArea_m2 = median(abs(diff(x)))*median(abs(diff(y)));
    assert(isfinite(pixelArea_m2) && pixelArea_m2>0, ...
        'Invalid ALS pixel area in %s',filename);

    maskRows = find(arrayfun(@(e) same_day(e.Date,Date(is)),QCMasks));
    assert(numel(maskRows)<=1, ...
        'Duplicate QC mask entries for %s',datestr(Date(is)));
    polygons = {};
    if ~isempty(maskRows)
        entry = QCMasks(maskRows);
        assert(strcmpi(char(entry.ALSFile),file.name), ...
            'QC mask ALSFile does not match %s',file.name);
        polygons = entry.Polygons;
        assert(iscell(polygons),'QC polygons must be a cell array.');
    end
    NQCMaskPolygons(is) = numel(polygons);

    nBefore = 0;
    nAfter = 0;
    sumZ = 0;
    sumZ2 = 0;

    % Same full-resolution, blockwise QC rasterization as original A59.
    for r0 = 1:blockRows:size(Z,1)
        rr = r0:min(r0+blockRows-1,size(Z,1));
        zb = Z(rr,:);
        nBefore = nBefore + nnz(isfinite(zb));
        zb = apply_qc_polygons(zb,x,y(rr),polygons);
        values = double(zb(isfinite(zb)));
        nAfter = nAfter + numel(values);
        sumZ = sumZ + sum(values);
        sumZ2 = sumZ2 + sum(values.^2);
    end

    assert(nAfter>0,'No valid QC-filtered pixels in %s',file.name);
    MeanAll_m(is) = sumZ/nAfter;
    StdAll_m(is) = sqrt(max(0,sumZ2/nAfter - MeanAll_m(is)^2));
    PixelsAll(is) = nAfter;
    AreaAll_km2(is) = nAfter*pixelArea_m2/1e6;
    AreaBeforeMask_km2(is) = nBefore*pixelArea_m2/1e6;
    QCMaskedArea_km2(is) = (nBefore-nAfter)*pixelArea_m2/1e6;

    fprintf('%2d | %s | mean %.4f m | SD %.4f m | area %.2f km2 | QC %.3f km2 (%d polygons)\n', ...
        is,datestr(Date(is),'dd-mmm-yyyy'),MeanAll_m(is), ...
        StdAll_m(is),AreaAll_km2(is),QCMaskedArea_km2(is), ...
        NQCMaskPolygons(is));
    clear S Z
end

ALS = table(Date,ALSFile,MeanAll_m,StdAll_m,AreaAll_km2, ...
    AreaBeforeMask_km2,QCMaskedArea_km2,PixelsAll,NQCMaskPolygons);
% Legacy aliases compatible with other A57 consumers.
ALS.MeanSnowSurfaceFreeboard_m = ALS.MeanAll_m;
ALS.StdSnowSurfaceFreeboard_m = ALS.StdAll_m;
ALS.ValidArea_km2 = ALS.AreaAll_km2;
ALS.ValidAreaBeforeMask_km2 = ALS.AreaBeforeMask_km2;
ALS.ValidPixels = ALS.PixelsAll;

SourceALSDirectory = alsDir;
SourceQCMaskFile = qcFile;
ProcessingNote = ['Full-resolution regional mean snow-surface freeboard ' ...
    'after original A13 QC exclusion polygons. No SYI classification, ' ...
    'ridge selection, or spatial subsampling.'];

if ~isfolder(processedDir), mkdir(processedDir); end
save(outputFile,'ALS','SourceALSDirectory','SourceQCMaskFile','ProcessingNote');
fprintf('\nSaved: %s\n',outputFile);

% =========================================================
% LOCAL FUNCTIONS
% =========================================================
function tf = same_day(a,b)
    assert(isdatetime(a) && ~isempty(a),'QC Date must be datetime.');
    a = a(1);
    a.TimeZone = 'UTC';
    b = b(1);
    b.TimeZone = 'UTC';
    tf = dateshift(a,'start','day')==dateshift(b,'start','day');
end

function Z = apply_qc_polygons(Z,x,y,polygons)
    assert(size(Z,1)==numel(y) && size(Z,2)==numel(x), ...
        'QC masking: ALS dimensions mismatch.');
    for ip = 1:numel(polygons)
        P = double(polygons{ip});
        assert(size(P,2)==2 && size(P,1)>=3 && all(isfinite(P(:))), ...
            'Invalid QC exclusion polygon.');
        ix = find(x>=min(P(:,1)) & x<=max(P(:,1)));
        iy = find(y>=min(P(:,2)) & y<=max(P(:,2)));
        if isempty(ix) || isempty(iy), continue; end
        for i0 = 1:256:numel(iy)
            rr = iy(i0:min(i0+255,numel(iy)));
            [XX,YY] = meshgrid(x(ix),y(rr));
            inside = inpolygon(XX,YY,P(:,1),P(:,2));
            if any(inside(:))
                block = Z(rr,ix);
                block(inside) = NaN;
                Z(rr,ix) = block;
            end
        end
    end
end
