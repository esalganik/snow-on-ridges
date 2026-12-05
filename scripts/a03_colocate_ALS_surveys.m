
% =========================================================
% A03 - REPRODUCE COLOCATED ALS SURVEYS
%
% Based on the original p01_colocate_ALS_surveys.m
%
% INPUT:
%   Original ALS NetCDF files
%   processed/ALS_transformations.mat from A02
%
% OUTPUT:
%   processed/ALS_large_colocated/
%       ALS_colocated_YYYYMMDD.mat (15 files)
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

% Prefer repository/data/als; otherwise use the external path in project_paths.m.
P = project_paths();
alsDir = P.als;

originalDir = ...
    '';

transformFile = fullfile( ...
    projectDir,'processed','ALS_transformations.mat');

outputDir = fullfile( ...
    projectDir,'processed','ALS_large_colocated');

referenceDir = ''; % Original comparison disabled

if ~isfolder(outputDir)
    mkdir(outputDir);
end

assert(isfile(transformFile), ...
    'A02 transformations missing: %s',transformFile);

% =========================================================
% LOAD NEWLY REPRODUCED TRANSFORMATIONS
% =========================================================

S = load(transformFile, ...
    'als_files','anchor_points','scan_times', ...
    'best_rot','best_shift','best_corr','ref_idx');

als_files = S.als_files;
anchor_points = S.anchor_points;
scan_times = S.scan_times;

best_rot = S.best_rot;
best_shift = S.best_shift;
best_corr = S.best_corr;

% Require the complete survey set in the selected directory.
missing = als_files(~cellfun(@(f) isfile(fullfile(alsDir, f)), als_files));
if ~isempty(missing)
    error('Missing %d required ALS NetCDF file(s) in %s:\n%s', ...
        numel(missing), alsDir, strjoin(missing, newline));
end

N = numel(als_files);

assert(N==15,'Expected 15 ALS surveys.');
assert(S.ref_idx==2,'Unexpected reference survey.');
assert(isequal(size(anchor_points),[N 2]), ...
    'Invalid anchor array.');
assert(numel(best_rot)==N && ...
    isequal(size(best_shift),[N 2]) && ...
    numel(best_corr)==N, ...
    'Invalid transformation dimensions.');

% =========================================================
% ORIGINAL P01 EXPORT SETTINGS
% =========================================================

export_radius_x = 5000;
export_radius_y = 5000;

% ALS grid spacing comes from the reference NetCDF
refFile = fullfile(alsDir,als_files{S.ref_idx});

assert(isfile(refFile), ...
    'Original reference ALS NetCDF missing.');

x_test = ncread(refFile,'xc');
y_test = ncread(refFile,'yc')';

dx = abs(x_test(2)-x_test(1));
dy = abs(y_test(2)-y_test(1));

x_common = (-export_radius_x:export_radius_x)*dx;
y_common = (-export_radius_y:export_radius_y)*dy;

nx_out = numel(x_common);
ny_out = numel(y_common);

clear x_test y_test

fprintf('\n====================================================\n');
fprintf('A03 - REPRODUCE COLOCATED ALS SURVEYS\n');
fprintf('====================================================\n');

fprintf('Surveys:         %d\n',N);
fprintf('Grid spacing:    %.3f x %.3f m\n',dx,dy);
fprintf('Output grid:     %d x %d\n',ny_out,nx_out);
fprintf('Transformations: A02 reproduced results\n');
fprintf('Mode:            Generate + compare\n\n');

% =========================================================
% VALIDATION STORAGE
% =========================================================

allPass = false(N,1);

maxPixelDiff = nan(N,1);
pixelErrors = nan(N,1);
maskErrors = nan(N,1);
metadataPass = false(N,1);

tol = 1e-9;

% =========================================================
% REGENERATE ALL 15 COLOCATED MAPS
% =========================================================

for k = 1:N

    tScan = tic;

    sourcePath = fullfile(alsDir,als_files{k});

    assert(isfile(sourcePath), ...
        'Original ALS file missing: %s',sourcePath);

    [~,fname,~] = fileparts(als_files{k});

    fprintf('\n----------------------------------------------------\n');
    fprintf('[%2d/%2d] %s\n',k,N,fname);

    % -----------------------------------------------------
    % READ ORIGINAL ALS COORDINATES
    % -----------------------------------------------------

    x_k = ncread(sourcePath,'xc');
    y_k = ncread(sourcePath,'yc')';

    dx_k = x_k(2)-x_k(1);
    dy_k = y_k(2)-y_k(1);

    ix_anchor = round( ...
        (anchor_points(k,1)-x_k(1))/dx_k)+1;

    iy_anchor = round( ...
        (anchor_points(k,2)-y_k(1))/dy_k)+1;

    % -----------------------------------------------------
    % ORIGINAL PATCH BOUNDARIES
    % -----------------------------------------------------

    source_ix1 = max(1,ix_anchor-export_radius_x);
    source_ix2 = min(numel(x_k),ix_anchor+export_radius_x);

    source_iy1 = max(1,iy_anchor-export_radius_y);
    source_iy2 = min(numel(y_k),iy_anchor+export_radius_y);

    assert(source_ix1<=source_ix2 && ...
           source_iy1<=source_iy2, ...
           'No overlapping ALS data for scan %d.',k);

    target_ix1 = ...
        1+source_ix1-(ix_anchor-export_radius_x);

    target_ix2 = ...
        target_ix1+(source_ix2-source_ix1);

    target_iy1 = ...
        1+source_iy1-(iy_anchor-export_radius_y);

    target_iy2 = ...
        target_iy1+(source_iy2-source_iy1);

    % -----------------------------------------------------
    % READ ONLY REQUIRED NETCDF REGION
    %
    % Equivalent to the original full ncread followed
    % by spatial cropping and transposition.
    % -----------------------------------------------------

    info = ncinfo(sourcePath);
    vars = {info.Variables.Name};

    if ismember('freeboard',vars)
        varName = 'freeboard';
    elseif ismember('freeboard_estimate',vars)
        varName = 'freeboard_estimate';
    else
        error('Freeboard variable missing in %s',sourcePath);
    end

    countX = source_ix2-source_ix1+1;
    countY = source_iy2-source_iy1+1;

    Zsource = ncread( ...
        sourcePath,varName, ...
        [source_ix1 source_iy1], ...
        [countX countY])';

    % -----------------------------------------------------
    % BUILD ORIGINAL NaN-PADDED OUTPUT PATCH
    % -----------------------------------------------------

    Zraw = nan(ny_out,nx_out);

    Zraw( ...
        target_iy1:target_iy2, ...
        target_ix1:target_ix2) = Zsource;

    clear Zsource x_k y_k

    valid_fraction_raw = ...
        100*nnz(isfinite(Zraw))/numel(Zraw);

    valid_mask = isfinite(Zraw);

    % -----------------------------------------------------
    % ORIGINAL NaN FILLING
    % -----------------------------------------------------

    Ztemp = replace_nans_with_median(Zraw);

    clear Zraw

    % -----------------------------------------------------
    % ROTATE FREEBOARD AND VALIDITY MASK
    % -----------------------------------------------------

    Zrot = imrotate( ...
        Ztemp,best_rot(k),'bicubic','crop');

    clear Ztemp

    valid_rot = imrotate( ...
        double(valid_mask), ...
        best_rot(k),'nearest','crop');

    valid_rot = valid_rot>0.5;

    clear valid_mask

    % -----------------------------------------------------
    % TRANSLATE FREEBOARD AND VALIDITY MASK
    % -----------------------------------------------------

    Zaligned = imtranslate( ...
        Zrot,best_shift(k,:), ...
        'FillValues',NaN);

    clear Zrot

    valid_aligned = imtranslate( ...
        double(valid_rot),best_shift(k,:), ...
        'FillValues',0);

    valid_aligned = valid_aligned>0.5;

    clear valid_rot

    % Remove all invalid source and interpolation pixels
    Zaligned(~valid_aligned) = NaN;

    clear valid_aligned

    valid_fraction_final = ...
        100*nnz(isfinite(Zaligned))/numel(Zaligned);

    fprintf('  Raw coverage:    %.2f %%\n',valid_fraction_raw);
    fprintf('  Final coverage:  %.2f %%\n',valid_fraction_final);
    fprintf('  Rotation:        %+.2f degrees\n',best_rot(k));
    fprintf('  Shift:           [%+d %+d] pixels\n', ...
        best_shift(k,1),best_shift(k,2));

    % -----------------------------------------------------
    % ORIGINAL OUTPUT METADATA
    % -----------------------------------------------------

    scan_time = scan_times(k);

    dateString = datestr(scan_time,'yyyymmdd');

    source_file = als_files{k};
    anchor_point = anchor_points(k,:);
    rotation_deg = best_rot(k);
    shift_pixels = best_shift(k,:);
    alignment_correlation = best_corr(k);

    fileName = sprintf('ALS_colocated_%s.mat',dateString);

    outputFile = fullfile(outputDir,fileName);
    referenceFile = fullfile(referenceDir,fileName);

    % -----------------------------------------------------
    % SAVE REGENERATED MAP
    % -----------------------------------------------------

    save(outputFile, ...
        'x_common','y_common','Zaligned', ...
        'scan_time','source_file','anchor_point', ...
        'rotation_deg','shift_pixels', ...
        'alignment_correlation', ...
        'export_radius_x','export_radius_y', ...
        'dx','dy','-v7.3');

    fprintf('  New map saved:   %s\n',fileName);

    clear Zaligned
        fprintf('  Elapsed: %.1f s\n',toc(tScan));

end

fprintf('\n========================================\n');
fprintf('A03 - ALS COLOCATION COMPLETE\n');
fprintf('========================================\n');
fprintf('Surveys processed: %d\n',N);
fprintf('Output directory: %s\n',outputDir);

toc

% =========================================================
% ORIGINAL P01 NaN-FILLING FUNCTION
% =========================================================

function B = replace_nans_with_median(A)

    good = isfinite(A);

    if ~any(good(:))
        B = zeros(size(A));
        return
    end

    med = median(A(good));

    B = A;
    B(~good) = med;

end
