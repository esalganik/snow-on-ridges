
% =========================================================
% A02 - CALCULATE ALS-TO-ALS TRANSFORMATIONS
%
% Reproduces the alignment from als_rov_extended.m
%
% Inputs:
%   - 15 original ALS NetCDF files
%   - Original manually selected ALS anchor coordinates
%
% Output:
%   processed/ALS_transformations.mat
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

outputDir = fullfile(projectDir,'processed');

if ~isfolder(outputDir)
    mkdir(outputDir);
end

% =========================================================
% ORIGINAL ALS SURVEYS
% =========================================================

als_files = { ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20191002T060527-20191002T064440-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20191020T010812-20191020T020722-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20191224T074016-20191224T091619-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20191225T140809-20191225T154011-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200107T092304-20200107T105236-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200121T103600-20200121T122819-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200128T063509-20200128T080711-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200204T071527-20200204T091021-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200212T085139-20200212T103142-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200217T090040-20200217T104943-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200227T115053-20200227T125254-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200321T081331-20200321T100825-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200408T082542-20200408T101815-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200423T074432-20200423T093134-fv2p0.nc', ...
    'awi-mosaic-l4-als-vq580-stere-0p50m-20200510T135817-20200510T154321-fv2p0.nc' ...
};

% Require the complete survey set in the selected directory.
missing = als_files(~cellfun(@(f) isfile(fullfile(alsDir, f)), als_files));
if ~isempty(missing)
    error('Missing %d required ALS NetCDF file(s) in %s:\n%s', ...
        numel(missing), alsDir, strjoin(missing, newline));
end

% =========================================================
% ORIGINAL MANUALLY SELECTED ANCHORS
% =========================================================

anchor_points = [ ...
     22868   5192;   % Oct 02
      -128   -182;   % Oct 20
      -124   -177;   % Dec 24
      -126   -177;   % Dec 25
      -124   -176;   % Jan 07
      -125   -185;   % Jan 21
      -126   -184;   % Jan 28
      -129   -177;   % Feb 04
      -128   -181;   % Feb 12
      -128   -182;   % Feb 17
      -129   -183;   % Feb 27
      -164    -96;   % Mar 21
      -147   -145;   % Apr 08
      -136   -153;   % Apr 23
      -100   -165];  % May 10

% =========================================================
% ORIGINAL ALIGNMENT SETTINGS
% =========================================================

ref_idx = 2;             % 20 October 2019

correlation_radius = 250;

coarse_angles = -84:2:40;

fine_angle_range = 4;
fine_angles_step = 0.2;

max_shift = 10;

N = numel(als_files);

best_rot = zeros(N,1);
best_shift = zeros(N,2);
best_corr = zeros(N,1);
scan_times = NaT(N,1);

Zpatch_corr = cell(N,1);

% =========================================================
% COORDINATE SYSTEM
% =========================================================

refFile = fullfile(alsDir,als_files{ref_idx});

assert(isfile(refFile),'Reference ALS file missing.');

x_ref = ncread(refFile,'xc');
y_ref = ncread(refFile,'yc')';

dx = x_ref(2)-x_ref(1);
dy = y_ref(2)-y_ref(1);

% =========================================================
% EXTRACT 501 x 501 CORRELATION PATCHES
% =========================================================

fprintf('\n============================================\n');
fprintf('A02 - ALS TRANSFORMATIONS\n');
fprintf('============================================\n');
fprintf('Reference: 20 October 2019\n');
fprintf('Correlation patch: 501 x 501 pixels\n');
fprintf('Number of scans: %d\n\n',N);

for k = 1:N

    filePath = fullfile(alsDir,als_files{k});

    assert(isfile(filePath), ...
        'Missing ALS file: %s',filePath);

    fprintf('[%2d/%2d] Loading %s\n', ...
        k,N,als_files{k}(end-39:end));

    x = ncread(filePath,'xc');
    y = ncread(filePath,'yc')';

    % Original coordinate-to-index calculation
    ix = round( ...
        (anchor_points(k,1)-x(1))/dx)+1;

    iy = round( ...
        (anchor_points(k,2)-y(1))/dy)+1;

    radius = correlation_radius;

    assert(ix-radius>=1 && ix+radius<=numel(x) && ...
           iy-radius>=1 && iy+radius<=numel(y), ...
           'Correlation patch outside ALS grid, scan %d.',k);

    % Original algorithm reads freeboard and transposes it.
    % Here we read only the required NetCDF hyperslab,
    % producing the same pixel array.
    info = ncinfo(filePath);
    vars = {info.Variables.Name};

    if ismember('freeboard',vars)
        variableName = 'freeboard';
    elseif ismember('freeboard_estimate',vars)
        variableName = 'freeboard_estimate';
    else
        error('No freeboard variable in %s',filePath);
    end

    Z = ncread( ...
        filePath,variableName, ...
        [ix-radius,iy-radius], ...
        [2*radius+1,2*radius+1])';

    Zpatch_corr{k} = replace_nans_with_median(Z);

    token = regexp(als_files{k}, ...
        '\d{8}T\d{6}','match','once');

    scan_times(k) = datetime(token, ...
        'InputFormat','yyyyMMdd''T''HHmmss');

    clear Z x y

end

% =========================================================
% INDEPENDENT ALIGNMENT
% =========================================================

Zref = Zpatch_corr{ref_idx};

best_rot(ref_idx) = 0;
best_shift(ref_idx,:) = [0 0];
best_corr(ref_idx) = 1;

fprintf('\nCalculating transformations...\n\n');

for k = 1:N

    if k==ref_idx

        fprintf('[%2d/%2d] Reference scan\n',k,N);
        continue

    end

    Zmoving = Zpatch_corr{k};

    corr_max = -Inf;
    rot_best = 0;
    shift_best = [0 0];

    % =====================================================
    % COARSE ROTATION SEARCH
    % =====================================================

    for ang = coarse_angles

        Zrot = imrotate( ...
            Zmoving,ang,'bicubic','crop');

        Zrot = replace_nans_with_median(Zrot);

        C = normxcorr2(Zrot,Zref);

        % Preserve original peak-selection method
        [~,imax] = max(abs(C(:)));

        [ypeak,xpeak] = ...
            ind2sub(size(C),imax);

        shift = [ ...
            xpeak-size(Zrot,2), ...
            ypeak-size(Zrot,1)];

        if abs(shift(1))>max_shift
            continue
        end

        curMax = max(C(:));

        if curMax>corr_max

            corr_max = curMax;
            rot_best = ang;
            shift_best = shift;

        end
    end

    % =====================================================
    % FINE ROTATION SEARCH
    % =====================================================

    fine_angles = ...
        rot_best-fine_angle_range : ...
        fine_angles_step : ...
        rot_best+fine_angle_range;

    corr_max_fine = corr_max;

    for ang = fine_angles

        Zrot = imrotate( ...
            Zmoving,ang,'bicubic','crop');

        Zrot = replace_nans_with_median(Zrot);

        C = normxcorr2(Zrot,Zref);

        [~,imax] = max(abs(C(:)));

        [ypeak,xpeak] = ...
            ind2sub(size(C),imax);

        shift = [ ...
            xpeak-size(Zrot,2), ...
            ypeak-size(Zrot,1)];

        if abs(shift(1))>max_shift
            continue
        end

        curMax = max(C(:));

        if curMax>corr_max_fine

            corr_max_fine = curMax;
            rot_best = ang;
            shift_best = shift;

        end
    end

    % Store independently calculated results
    best_rot(k) = rot_best;
    best_shift(k,:) = shift_best;
    best_corr(k) = corr_max_fine;

    fprintf(['[%2d/%2d] %s  rot=%+7.2f deg  ' ...
        'shift=[%+4d %+4d] px  corr=%.6f\n'], ...
        k,N,datestr(scan_times(k),'yyyy-mm-dd'), ...
        best_rot(k), ...
        best_shift(k,1),best_shift(k,2), ...
        best_corr(k));

end

clear Zpatch_corr

% =========================================================
% SAVE NEW RESULTS
% =========================================================

outputFile = fullfile(outputDir, ...
    'ALS_transformations.mat');

save(outputFile, ...
    'als_files', ...
    'anchor_points', ...
    'scan_times', ...
    'best_rot', ...
    'best_shift', ...
    'best_corr', ...
    'ref_idx', ...
    'correlation_radius', ...
    'coarse_angles', ...
    'fine_angle_range', ...
    'fine_angles_step', ...
    'max_shift');

fprintf('\nNew transformations saved:\n%s\n',outputFile);

% =========================================================
% COMPARE AGAINST ORIGINAL RESULTS
% =========================================================

% originalFile = fullfile( ...
%     originalDir,'als_rov_extended.mat');
% 
% assert(isfile(originalFile), ...
%     'Original transformation file missing.');
% 
% O = load(originalFile, ...
%     'best_rot','best_shift','best_corr', ...
%     'anchor_points','scan_times');
% 
% dRot = max(abs(best_rot(:)-O.best_rot(:)));
% dShift = max(abs(best_shift(:)-O.best_shift(:)));
% dCorr = max(abs(best_corr(:)-O.best_corr(:)));
% 
% anchorsMatch = isequaln( ...
%     anchor_points,O.anchor_points);
% 
% datesMatch = isequaln( ...
%     scan_times,O.scan_times);
% 
% tol = 1e-9;
% 
% fprintf('\n============================================\n');
% fprintf('A02 - REPRODUCIBILITY RESULTS\n');
% fprintf('============================================\n');
% 
% fprintf('Scans:                %d\n',N);
% fprintf('Maximum rotation diff: %.12g degrees\n',dRot);
% fprintf('Maximum shift diff:    %.12g pixels\n',dShift);
% fprintf('Maximum corr diff:     %.12g\n',dCorr);
% fprintf('Anchors match:         %d\n',anchorsMatch);
% fprintf('Dates match:           %d\n',datesMatch);
% 
% if dRot<=tol && dShift<=tol && ...
%         dCorr<=tol && anchorsMatch && datesMatch
% 
%     fprintf('\nRESULT: PASS\n');
% 
% else
% 
%     fprintf('\nRESULT: CHECK\n');
% 
% end
% 
% fprintf('\nOriginal project unchanged.\n');

toc

% =========================================================
% ORIGINAL NaN FILLING
% =========================================================

function B = replace_nans_with_median(A)

    if all(isnan(A(:)))
        error('Patch contains only NaNs.');
    end

    med = median(A(~isnan(A)));

    if isempty(med) || ~isfinite(med)
        med = 0;
    end

    B = A;
    B(isnan(B)) = med;

end
