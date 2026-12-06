
% =========================================================
% 01 - REPRODUCE WHOLE-SCAN ALS MODAL FREEBOARD
%
% Input:  15 original ALS NetCDF files
% Output: processed/ALS_whole_scan_modal_freeboard.mat
% =========================================================

clear;

% =========================================================
% PATHS
% =========================================================

% Repository root (one level above scripts)
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

% Original ALS NetCDF files
% Prefer repository/data/als; otherwise use the external path in project_paths.m.
P = project_paths();
alsDir = P.als;

% Reproducibility outputs
outputDir = fullfile(projectDir,'processed');

if ~isfolder(outputDir)
    mkdir(outputDir);
end

% Check input directory
assert(isfolder(alsDir), ...
    'ALS input directory not found: %s',alsDir);

fprintf('Repository: %s\n',projectDir);
fprintf('ALS inputs: %s\n',alsDir);
fprintf('Output:     %s\n',outputDir);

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

N = numel(als_files);

% Original histogram settings
bin_width = 0.01;
mode_range = [-0.2 0.8];

edges = mode_range(1):bin_width:mode_range(2);
centers = edges(1:end-1)+bin_width/2;

modal_freeboard = nan(N,1);
mean_freeboard = nan(N,1);
median_freeboard = nan(N,1);
n_valid = nan(N,1);
scan_times = NaT(N,1);

fprintf('\nREPRODUCIBILITY STEP 01: MODAL FREEBOARD\n');
fprintf('========================================\n');

% =========================================================
% PROCESS ORIGINAL NETCDF FILES
% =========================================================

for k = 1:N

    filePath = fullfile(alsDir,als_files{k});

    assert(isfile(filePath), ...
        'Missing original ALS file: %s',filePath);

    info = ncinfo(filePath);
    variables = {info.Variables.Name};

    if ismember('freeboard',variables)
        Z = ncread(filePath,'freeboard');
    elseif ismember('freeboard_estimate',variables)
        Z = ncread(filePath,'freeboard_estimate');
    else
        error('No freeboard variable: %s',filePath);
    end

    token = regexp(als_files{k}, ...
        '\d{8}T\d{6}','match','once');

    scan_times(k) = datetime(token, ...
        'InputFormat','yyyyMMdd''T''HHmmss');

    z_valid = double(Z(isfinite(Z)));

    n_valid(k) = numel(z_valid);

    if ~isempty(z_valid)

        mean_freeboard(k) = mean(z_valid);
        median_freeboard(k) = median(z_valid);

        % histcounts ignores values outside edges. Avoid copying the
        % in-range values; preserve the first maximum and empty-case NaN.
        counts = histcounts(z_valid,edges);
        if any(counts)
            [~,imax] = max(counts);
            modal_freeboard(k) = centers(imax);
        end
    end

    fprintf('[%2d/%2d] %s  mode=%.3f m\n', ...
        k,N,datestr(scan_times(k),'yyyy-mm-dd'), ...
        modal_freeboard(k));

    clear Z z_valid

end

% =========================================================
% SAVE RESULTS
% =========================================================

outputFile = fullfile(outputDir, ...
    'ALS_whole_scan_modal_freeboard.mat');

save(outputFile, ...
    'als_files','scan_times', ...
    'modal_freeboard','mean_freeboard', ...
    'median_freeboard','n_valid', ...
    'bin_width','mode_range');

fprintf('\nOutput saved:\n%s\n',outputFile);

