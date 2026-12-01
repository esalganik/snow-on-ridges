function e01_prepare_UMDRDA_geometry()
% PREPARE_UMDRDA_T60_GEOMETRY
% One-time cache of observed monthly UMD-RDA 25-km EASE2 ridge geometry.
%
% Read-only source files:
%   <project>/data/UMD-RDA_grid/        (recursive monthly NetCDF search)
% Output (cached):
%   <project>/processed/UMDRDA_T60_geometry.mat
%
% T60 fields: sail_D_T60 = spacing (m), sail_H_T60 = height (m),
%             sail_W_T60 = half-height width (m).
% The matching *_n fields are retained to allow different QC later.
% No interpolation, averaging, prediction or upscaling is performed.
% Source: https://doi.org/10.1594/PANGAEA.990274
%
% The MAT file is v7.3 and is written slice by slice; subsequent
% processing can read only the necessary months using matfile.
%
% NOTE: "W" here is the PANGAEA FWHM width; it is NOT the locally
% orientation-corrected FWHM width of the 43 tracked ridges.

% ---------------------------- SETTINGS ----------------------------------
minLatitude = 60;         % Arctic grid subset; outside is set to NaN
minCount = 1;             % Require at least this many observations
overwriteCache = false;   % Change to true only to rebuild intentionally
% -------------------------------------------------------------------------

P = project_paths();
sourceDir = fullfile(P.root,'data','UMD-RDA_grid');
outputDir = P.processed;
outputFile = fullfile(outputDir,'UMDRDA_T60_geometry.mat');
tmpFile = fullfile(outputDir,'UMDRDA_T60_geometry.partial.mat');

assert(isfolder(sourceDir),'Input folder not found: %s',sourceDir);
if ~isfolder(outputDir), mkdir(outputDir); end
if isfile(outputFile) && ~overwriteCache
    fprintf('Cache already exists (not overwritten):\n%s\n',outputFile);
    fprintf('Set overwriteCache = true to rebuild it.\n');
    return;
end
assert(~isfile(tmpFile), ...
    'Partial cache exists: %s\nInspect/remove it before rerunning.',tmpFile);

% Discover monthly NetCDFs; avoid duplicate root/recursive directory hits.
F = [dir(fullfile(sourceDir,'**','*.nc'));dir(fullfile(sourceDir,'*.nc'))];
codes = zeros(0,1);
paths = cell(0,1);
for q=1:numel(F)
    name = F(q).name;
    if ~contains(upper(name),'UMDRDA') || ~contains(upper(name),'25000M')
        continue;
    end
    mm = regexp(name,'(?<!\d)(20\d{4})(?!\d)','match','once');
    if isempty(mm), continue; end
    code = str2double(mm);
    if mod(code,100)<1 || mod(code,100)>12, continue; end
    p = fullfile(F(q).folder,name);
    existing = find(codes == code,1);
    if ~isempty(existing)
        assert(strcmpi(paths{existing},p), ...
            'Different input NetCDF files for month %06d:\n%s\n%s', ...
            code,paths{existing},p);
        continue;
    end
    codes(end+1,1) = code; %#ok<AGROW>
    paths{end+1,1} = p; %#ok<AGROW>
end
assert(~isempty(codes),'No matching UMD-RDA 25000M monthly .nc files found.');
[codes,order] = sort(codes);
paths = paths(order);
t = datetime(floor(codes/100),mod(codes,100),1);
nMonths = numel(paths);

% Read and verify coordinate grid.
x = double(ncread(paths{1},'x_proj'));
y = double(ncread(paths{1},'y_proj'));
latitude = single(ncread(paths{1},'latitude'));
longitude = single(ncread(paths{1},'longitude'));
gridSize = [numel(x), numel(y)];
assert(isequal(size(latitude),gridSize) && ...
       isequal(size(longitude),gridSize), ...
       'Unexpected coordinate-grid dimensions.');
domain = isfinite(latitude) & latitude >= minLatitude;

% Document the extraction rules and source files.
Metadata = struct();
Metadata.description = 'Monthly observed UMD-RDA 25-km EASE2 ridge T60 data';
Metadata.sourceDOI = '10.1594/PANGAEA.990274';
Metadata.sourceDir = sourceDir;
Metadata.sourceFiles = paths;
Metadata.monthCode = codes;
Metadata.time = t;
Metadata.minLatitude_deg = minLatitude;
Metadata.minCount = minCount;
Metadata.units = 'D, H, W: metres; ND, NH, NW: observation counts';
Metadata.variableNames = {'sail_D_T60','sail_H_T60','sail_W_T60'};
Metadata.widthDefinition = 'Published T60 half-height sail width (not orientation corrected)';
Metadata.processing = 'Raw monthly grids; invalid, zero or below-count values set to NaN independently for each variable';
Metadata.gridSize = gridSize;

% Save metadata first and then append each monthly layer through matfile.
% Working in a partial file prevents an interrupted job from replacing the
% completed cache.
save(tmpFile,'Metadata','x','y','latitude','longitude','domain','t','codes', ...
    '-v7.3');
M = matfile(tmpFile,'Writable',true);
nx = gridSize(1); ny = gridSize(2);
% Extend to full array size before streaming monthly layers.
M.D(nx,ny,nMonths) = single(NaN);
M.H(nx,ny,nMonths) = single(NaN);
M.W(nx,ny,nMonths) = single(NaN);
M.ND(nx,ny,nMonths) = single(NaN);
M.NH(nx,ny,nMonths) = single(NaN);
M.NW(nx,ny,nMonths) = single(NaN);

fprintf('\nUMD-RDA T60 CACHE\n');
fprintf('Input:  %s\nOutput: %s\n',sourceDir,outputFile);
fprintf('Months: %d (%s to %s)\n',nMonths,datestr(t(1),'mmm yyyy'),datestr(t(end),'mmm yyyy'));
fprintf('Grid: %d x %d; latitude >= %.1f; minimum count %d\n', ...
    nx,ny,minLatitude,minCount);

names = {'sail_D_T60','sail_H_T60','sail_W_T60'};
nJoint = zeros(nMonths,1);
for k = 1:nMonths
    file = paths{k};
    assert(isequal(double(ncread(file,'x_proj')),x) && ...
           isequal(double(ncread(file,'y_proj')),y), ...
           'Coordinate axes differ in %s',file);
    thisLat = single(ncread(file,'latitude'));
    assert(isequaln(thisLat,latitude), ...
           'Latitude coordinates differ in %s',file);

    vals = cell(1,3); counts = cell(1,3);
    valid = cell(1,3);
    for j = 1:3
        v = single(ncread(file,names{j}));
        c = single(ncread(file,[names{j} '_n']));
        assert(isequal(size(v),gridSize) && isequal(size(c),gridSize), ...
            'Unexpected size for %s in %s',names{j},file);
        good = domain & isfinite(v) & v > 0 & ...
               isfinite(c) & c >= minCount;
        v(~good) = NaN;
        c(~domain | ~isfinite(c)) = NaN;
        vals{j} = v;
        counts{j} = c;
        valid{j} = good;
    end

    M.D(:,:,k) = vals{1};
    M.H(:,:,k) = vals{2};
    M.W(:,:,k) = vals{3};
    M.ND(:,:,k) = counts{1};
    M.NH(:,:,k) = counts{2};
    M.NW(:,:,k) = counts{3};

    nJoint(k) = nnz(valid{1} & valid{2} & valid{3});
    fprintf('%s: D %6d | H %6d | W %6d | all three %6d cells\n', ...
        datestr(t(k),'yyyy-mm'),nnz(valid{1}),nnz(valid{2}), ...
        nnz(valid{3}),nJoint(k));
end
clear M;
% Write a tiny monthly summary to the partial file, then publish cache.
save(tmpFile,'nJoint','-append');
[ok,msg] = movefile(tmpFile,outputFile,'f');
assert(ok,'Could not finalize cache: %s',msg);
fprintf('\nSaved cache:\n%s\n',outputFile);
fprintf('Source NetCDF files remain unchanged.\n');
end
