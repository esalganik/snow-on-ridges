close all
% =========================================================
% A1 - REGIONAL RIDGE STATISTICS - MULTIDIRECTIONAL UPSCALING
% FULL-SCAN MODAL FREEBOARD AND REGIONAL QC MASKS.
% Uses SAVED modal freeboards from ALS_whole_scan_modal_freeboard.mat
% for ridge detection, height and width thresholds on all 15 surveys.
% Applies the supplied regional exclusion polygons.
% Saves the regional statistics in a MAT file.
% The valid sampled lengths and valid areas reflect these exclusions.
%
% Calculates ridge-crossing width, height and W/H using twelve
% sampling directions on the selected ALS surveys.
% Saves per-crossing morphology, directional statistics,
% per-survey distributions and predictor-domain diagnostics.
%
% Individual crossings in different directions are NOT independent
% ridges; no cross-direction de-duplication is attempted.
% Regional W/H uses a profile-crossing peak height, whereas the
% tracked-ridge W/H uses an along-crest mean height and representative
% width. Therefore DO NOT transfer the snow model uncritically.
%
% Main regional definitions:
%
% Ridge density:
%
%   D_R = N_ridges / L_valid
%
%   units: n km^-1
%
% Characteristic regional spacing:
%
%   S_char = 1000 / D_R
%
% This uses ALL valid profile length, including valid
% segments containing zero or one detected ridge.
%
% Conventional peak-to-peak spacing is also retained:
%
%   S_peak = mean(diff(ridge positions))
%
% but this is used only as an additional diagnostic.
%
% Ridge detection:
%
%   crest >= modal freeboard + 0.60 m
%
% Rayleigh separation:
%
%   modal-relative half-height criterion
%
% Width definitions:
%
%   fixed width:
%       modal freeboard + 0.45 m
%
%   half-height width:
%       mode + 0.5 * (crest - mode)
%
% Sail areal fraction:
%
%   unique fraction of valid transect length above
%   mode + 0.45 m within detected ridge sails
%
% Multiple transect directions:
%
%   0:15:165 degrees
%
% Cache logic:
%
%   force_recalculate = false
%
%   if statistics file exists:
%       load and summarize
%
%   if statistics file does not exist:
%       calculate and save
%
%   force_recalculate = true:
%       always recalculate
%
% =========================================================

base_dir = ...
    fileparts(fileparts(mfilename('fullpath')));

data_dir = ...
    fullfile( ...
    base_dir, ...
    'processed', 'ALS_large_colocated');

output_dir = ...
    fullfile(fileparts(fileparts(mfilename('fullpath'))),'processed','regional');

if ~isfolder(output_dir)
    mkdir(output_dir);
end

statistics_file = ...
    fullfile( ...
    output_dir, ...
    'regional_ridge_statistics_40ridge_dates_v4_masked_fullscan_mode.mat');

summary_csv_file = ...
    fullfile( ...
    output_dir, ...
    'regional_ridge_statistics_40ridge_dates_v4_masked_fullscan_mode.csv');

% =========================================================
% MANUAL ALS QC MASKS (selected with A13)
% =========================================================

qc_mask_file = fullfile(base_dir,'inputs','ALS_regional_QC_masks.mat');
assert(isfile(qc_mask_file), ...
    'QC mask file not found: %s',qc_mask_file);
Q = load(qc_mask_file,'Masks');
assert(isfield(Q,'Masks') && isstruct(Q.Masks), ...
    'QC mask file must contain the Masks structure from A13.');
QCMasks = Q.Masks;  % Preserve polygons in output and check cache changes.
clear Q

if ~isempty(QCMasks)
    assert(all(isfield(QCMasks,{'Date','ALSFile','Polygons'})), ...
        'QC masks must contain Date, ALSFile and Polygons.');
end
fprintf('ALS QC masks: %d survey entries read from %s\n', ...
    numel(QCMasks),qc_mask_file);

% =========================================================
% SAVED WHOLE-SCAN MODAL FREEBOARDS (43-RIDGE REFERENCE)
% =========================================================
% Important: these are already calculated from the original, full ALS
% NetCDF scans by modal_freeboard_full_scan.m; DO NOT recalculate here.
full_scan_mode_file = fullfile(base_dir, ...
    'processed','ALS_whole_scan_modal_freeboard.mat');
assert(isfile(full_scan_mode_file), ...
    'Missing saved whole-scan ALS modes: %s',full_scan_mode_file);
WM=load(full_scan_mode_file,'scan_times','modal_freeboard', ...
    'bin_width','mode_range');
assert(all(isfield(WM,{'scan_times','modal_freeboard'})), ...
    'Whole-scan MAT must contain scan_times and modal_freeboard.');
full_scan_dates=dateshift(WM.scan_times(:),'start','day');
full_scan_mode_values=double(WM.modal_freeboard(:));
assert(numel(full_scan_dates)==numel(full_scan_mode_values) && ...
    all(~isnat(full_scan_dates)) && ...
    all(isfinite(full_scan_mode_values)) && ...
    numel(unique(full_scan_dates))==numel(full_scan_dates), ...
    'Whole-scan modes require unique valid scan dates and finite values.');
assert(isfield(WM,'bin_width') && isfield(WM,'mode_range') && ...
    abs(double(WM.bin_width)-0.01)<1e-12 && ...
    isequal(double(WM.mode_range(:)'),[-0.2 0.8]), ...
    'Whole-scan histogram settings differ from the expected A1 settings.');
clear WM

% =========================================================
% RECALCULATION SWITCH
% =========================================================

force_recalculate = true;

% =========================================================
% SCANS
% =========================================================
% 'tracked_ridge_dates' uses dates from valid_scan_idx in the
% tracked-ridge statistics files.
% This uses the union of valid tracked-ridge dates, not necessarily
% the final quality-controlled model observations.
%
% Alternatively choose 'manual' and supply ALS file indices.
%
scan_selection_mode = 'manual';
scan_indices_manual = 1:15;

ridge_statistics_dir = fullfile(base_dir,'processed','ridge_statistics');
season_start = datetime(2019,10,1);

% Thresholds are descriptive population splits, NOT model limits.
width_narrow_threshold_m = 10;
width_broad_threshold_m = 20;
WH_group_split = 9.57;  % median of prior 40-ridge dataset

% =========================================================
% DIRECTIONS
%
% Twelve evenly spaced orientations over 180 degrees.
%
% 0 and 180 degrees are geometrically equivalent.
% =========================================================

transect_angles_deg = ...
    0:15:150+15;

% =========================================================
% SAMPLING SETTINGS
% =========================================================

transect_spacing_m = 5;

profile_sampling_m = 0.5;

transect_batch_size = 100;

minimum_profile_segment_m = 20;

% =========================================================
% RIDGE SETTINGS
% =========================================================

ridge_detection_offset = 0.60;

ridge_width_offset = 0.45;

minimum_width_m = 1;

maximum_width_m = 60;

% =========================================================
% ROUGHNESS SETTINGS
% =========================================================

roughness_half_width_m = 15;
roughness_radius_samples = ceil(roughness_half_width_m/profile_sampling_m)+1;

roughness_detrend_scale_m = 5;

% =========================================================
% MODAL FREEBOARD SETTINGS
% =========================================================

hist_bin_width = 0.01;

mode_range = [-0.2 0.8];

% =========================================================
% RESOLVE ALS SCANS AND TRACKED-RIDGE DATE SELECTION
% =========================================================

als_files = dir(fullfile(data_dir,'ALS_colocated_*.mat'));
if isempty(als_files)
    error('No ALS_colocated_*.mat files in %s',data_dir);
end
[~,ord] = sort({als_files.name});
als_files = als_files(ord);

als_dates = NaT(numel(als_files),1);
for iFile = 1:numel(als_files)
    tmp = load(fullfile(als_files(iFile).folder, ...
        als_files(iFile).name),'scan_time');
    if ~isfield(tmp,'scan_time') || isempty(tmp.scan_time)
        error('Missing scan_time in %s',als_files(iFile).name);
    end
    als_dates(iFile) = dateshift(tmp.scan_time(1),'start','day');
end

switch lower(scan_selection_mode)
    case 'tracked_ridge_dates'
        D = dir(fullfile(ridge_statistics_dir,'R*_statistics.mat'));
        D = D(~[D.isdir]);
        tracked_dates = NaT(0,1);
        n_tracked_files = 0;
        for iR = 1:numel(D)
            tok = regexp(D(iR).name,'^R(\d+)_statistics\.mat$', ...
                'tokens','once');
            if isempty(tok) || str2double(tok{1}) > 43
                continue
            end
            f = fullfile(D(iR).folder,D(iR).name);
            if ~isfile(f)
                continue
            end
            R = load(f,'scan_times','valid_scan_idx');
            if ~all(isfield(R,{'scan_times','valid_scan_idx'}))
                continue
            end
            kk = unique(R.valid_scan_idx(:));
            kk = kk(isfinite(kk) & kk == floor(kk) & ...
                kk >= 1 & kk <= numel(R.scan_times));
            if isempty(kk)
                continue
            end
            dates = dateshift(R.scan_times(kk),'start','day');
            dates = dates(:);
            tracked_dates = [tracked_dates; dates(~isnat(dates))]; %#ok<AGROW>
            n_tracked_files = n_tracked_files + 1;
        end
        if isempty(tracked_dates)
            error(['No tracked-ridge valid dates found. ' ...
                'Set scan_selection_mode to manual or check ridge_statistics_dir.']);
        end
        tracked_dates = unique(tracked_dates);
        missing_dates = setdiff(tracked_dates,als_dates);
        if ~isempty(missing_dates)
            warning('%d tracked-ridge dates lack a colocated ALS file.', ...
                numel(missing_dates));
            disp(missing_dates);
        end
        scan_indices = find(ismember(als_dates,tracked_dates))';
        fprintf('Tracked ridge files: %d, matched ALS dates: %d\n', ...
            n_tracked_files,numel(scan_indices));

    case 'manual'
        scan_indices = scan_indices_manual(:)';
    otherwise
        error('Unknown scan_selection_mode: %s',scan_selection_mode);
end

if isempty(scan_indices) || any(scan_indices < 1) || ...
        any(scan_indices > numel(als_files)) || ...
        numel(unique(scan_indices)) ~= numel(scan_indices)
    error('Invalid or empty selected ALS scan indices.');
end

fprintf('Selected scans and dates:\n');
for iScan = scan_indices
    fprintf('  %02d   %s\n',iScan,datestr(als_dates(iScan),'yyyy-mm-dd'));
end

% Align modes using survey DATE, not NC file order or local file index.
[matched,where]=ismember(als_dates(scan_indices),full_scan_dates);
assert(all(matched), ...
    'Whole-scan modal freeboards missing for one or more selected ALS dates.');
selected_mode_values=full_scan_mode_values(where);
assert(all(isfinite(selected_mode_values)), ...
    'Selected full-scan modal freeboards contain NaN or Inf.');
FullScanModeTable=table(scan_indices(:),als_dates(scan_indices(:)), ...
    selected_mode_values(:), ...
    'VariableNames',{'ScanIndex','Date','ModalFreeboard_m'});
FullScanModeSettings=struct( ...
    'SourceFile',full_scan_mode_file, ...
    'ScanIndex',FullScanModeTable.ScanIndex, ...
    'ScanDate',FullScanModeTable.Date, ...
    'Mode_m',FullScanModeTable.ModalFreeboard_m, ...
    'HistogramBinWidth_m',0.01, ...
    'HistogramRange_m',[-0.2 0.8]);
fprintf('Using SAVED whole-scan modes (no 5x5 km mode histogram).\n');
disp(FullScanModeTable);

% =========================================================
% DECIDE WHETHER TO PROCESS
% =========================================================

statistics_exist = ...
    isfile(statistics_file);

do_processing = ...
    force_recalculate || ...
    ~statistics_exist;

% Recalculate if cached data predate W/H outputs or scan selection changed.
if statistics_exist && ~do_processing
    info = whos('-file',statistics_file);
    names = {info.name};
    needed_vars = {'DirectionalStats','ScanSummary','CrossingStats', ...
        'scan_indices','transect_angles_deg','WH_group_split', ...
        'width_narrow_threshold_m','width_broad_threshold_m', ...
        'ridge_detection_offset','ridge_width_offset', ...
        'transect_spacing_m','profile_sampling_m'};
    if ~all(ismember(needed_vars,names))
        do_processing = true;
    else
        old = load(statistics_file,needed_vars{:});
        do_processing = ~isequal(old.scan_indices(:),scan_indices(:)) || ...
            ~isequal(old.transect_angles_deg(:),transect_angles_deg(:)) || ...
            old.WH_group_split ~= WH_group_split || ...
            old.width_narrow_threshold_m ~= width_narrow_threshold_m || ...
            old.width_broad_threshold_m ~= width_broad_threshold_m || ...
            old.ridge_detection_offset ~= ridge_detection_offset || ...
            old.ridge_width_offset ~= ridge_width_offset || ...
            old.transect_spacing_m ~= transect_spacing_m || ...
            old.profile_sampling_m ~= profile_sampling_m || ...
            ~all(ismember({'WHMean','WHMedian','WHP10','WHP90', ...
                'NarrowWidthPercent','BroadWidthPercent'}, ...
                old.ScanSummary.Properties.VariableNames)) || ...
            ~all(ismember({'WH','SeasonTime_100d'}, ...
                old.CrossingStats.Properties.VariableNames));
        clear old
    end
    % Mask edits must invalidate cached ridge detections and lengths.
    if ~do_processing
        existing_fields = whos('-file',statistics_file);
        if ~ismember('QCMasks',{existing_fields.name})
            do_processing = true;
        else
            cached_masks = load(statistics_file,'QCMasks');
            do_processing = ~isequaln(cached_masks.QCMasks,QCMasks);
            clear cached_masks
        end
    end
    % A different saved whole-scan mode vector must invalidate the cache.
    if ~do_processing
        cached_vars=whos('-file',statistics_file);
        if ~ismember('FullScanModeSettings',{cached_vars.name})
            do_processing=true;
        else
            MCache=load(statistics_file,'FullScanModeSettings');
            do_processing=~isequaln(MCache.FullScanModeSettings, ...
                FullScanModeSettings);
            clear MCache
        end
    end
    if do_processing
        fprintf('Cache incompatible with settings, QC masks or whole-scan modes: recomputing.\n');
    end
end

if do_processing

    if force_recalculate && statistics_exist

        fprintf('\n');
        fprintf('Existing A1 statistics will be recalculated.\n');

    else

        fprintf('\n');
        fprintf('No A1 statistics file found.\n');
        fprintf('Processing ALS scans now.\n');

    end

else

    fprintf('\n');
    fprintf('Existing A1 statistics found.\n');
    fprintf('Loading statistics without recalculation.\n');

end

% =========================================================
% PROCESS ALS DATA
% =========================================================

if do_processing

    files = als_files;  % already sorted and date-matched above

    if max(scan_indices) > numel(files)

        error( ...
            'Requested scan %d but only %d ALS files are available.', ...
            max(scan_indices), ...
            numel(files));

    end

    nScans = ...
        numel(scan_indices);

    nAngles = ...
        numel(transect_angles_deg);

    nRows = ...
        nScans*nAngles;

    % =====================================================
    % PREALLOCATE DIRECTIONAL OUTPUT
    % =====================================================

    ScanIndex = nan(nRows,1);

    Date = NaT(nRows,1);

    Angle_deg = nan(nRows,1);

    ModalFreeboard = nan(nRows,1);

    NDetectedRidges = nan(nRows,1);

    NMorphologyRidges = nan(nRows,1);

    NHalfWidths = nan(nRows,1);

    NRoughness = nan(nRows,1);

    NSpacingPairs = nan(nRows,1);

    TransectLength_km = nan(nRows,1);

    RidgeDensity_km = nan(nRows,1);

    CharacteristicSpacing_m = nan(nRows,1);

    PeakToPeakSpacingMean_m = nan(nRows,1);

    PeakToPeakSpacingMedian_m = nan(nRows,1);

    PeakToPeakSpacingSum_m = nan(nRows,1);

    HeightMean_m = nan(nRows,1);

    HeightSum_m = nan(nRows,1);

    WidthFixedMean_m = nan(nRows,1);

    WidthFixedSum_m = nan(nRows,1);

    WidthHalfMean_m = nan(nRows,1);

    WidthHalfSum_m = nan(nRows,1);

    RoughnessMean_m = nan(nRows,1);

    RoughnessSum_m = nan(nRows,1);

    SailArealFraction_percent = nan(nRows,1);

    SailLength_m = nan(nRows,1);

    % Additional moments for pooled standard deviations.
    HeightSumSq_m2 = nan(nRows,1);
    WidthFixedSumSq_m2 = nan(nRows,1);
    DensityCountSqOverLength = nan(nRows,1);

    % Individual crossing tables, one per scan and direction.
    CrossingByDirection = cell(nRows,1);
    % Cache exact accepted finite segment endpoints, in original loop order.
    % This avoids a second full-grid interpolation in the minimum-width core.
    ValidSegmentsByDirection = cell(nRows,1);
    ValidArea_km2 = nan(nScans,1);
    ValidAreaBeforeMask_km2 = nan(nScans,1);
    QCMaskedArea_km2 = zeros(nScans,1);
    NQCMaskPolygons = zeros(nScans,1);

    row_out = 0;

    % =====================================================
    % LOOP THROUGH SCANS
    % =====================================================

    for iscan = 1:nScans

        scan_idx = ...
            scan_indices(iscan);

        S = ...
            load( ...
            fullfile( ...
            files(scan_idx).folder, ...
            files(scan_idx).name), ...
            'x_common', ...
            'y_common', ...
            'Zaligned', ...
            'scan_time');

        x = ...
            S.x_common(:)';

        y = ...
            S.y_common(:);

        Z = ...
            S.Zaligned;

        scan_time = ...
            S.scan_time;
        clear S  % Avoid copy-on-write of the full grid during QC masking.

        % =================================================
        % APPLY A13 EXCLUSION POLYGONS BEFORE ANY STATISTICS
        % =================================================
        % Work in small row blocks inside each polygon's bounding box;
        % do not create a full 5 x 5 km meshgrid in memory.
        pixel_area_m2 = median(abs(diff(x)),'omitnan') * ...
            median(abs(diff(y)),'omitnan');
        n_valid_before = nnz(isfinite(Z));
        n_newly_masked = 0;
        today = dateshift(scan_time(1),'start','day');
        mask_rows = find(arrayfun(@(e) ...
            dateshift(e.Date,'start','day') == today,QCMasks));
        if numel(mask_rows)>1
            error('Multiple QC mask entries found for scan date %s.', ...
                datestr(today,'yyyy-mm-dd'));
        end
        if ~isempty(mask_rows)
            entry = QCMasks(mask_rows);
            assert(strcmpi(char(entry.ALSFile),files(scan_idx).name), ...
                'QC mask ALS filename mismatch for scan %d.',scan_idx);
            polygons = entry.Polygons;
            NQCMaskPolygons(iscan) = numel(polygons);
            for ip = 1:numel(polygons)
                P = double(polygons{ip});
                assert(size(P,2)==2 && size(P,1)>=3 && ...
                    all(isfinite(P(:))), ...
                    'Invalid QC polygon %d for scan %d.',ip,scan_idx);
                ix = find(x>=min(P(:,1)) & x<=max(P(:,1)));
                iy = find(y>=min(P(:,2)) & y<=max(P(:,2)));
                if isempty(ix) || isempty(iy)
                    warning('QC polygon %d is outside ALS scan %d.', ...
                        ip,scan_idx);
                    continue
                end
                % Chunked masking limits the temporary X/Y arrays.
                for i0 = 1:256:numel(iy)
                    rr = iy(i0:min(i0+255,numel(iy)));
                    [XX,YY] = meshgrid(x(ix),y(rr));
                    inside = inpolygon(XX,YY,P(:,1),P(:,2));
                    if any(inside(:))
                        block = Z(rr,ix);
                        n_newly_masked = n_newly_masked + ...
                            nnz(inside & isfinite(block));
                        block(inside) = NaN;
                        Z(rr,ix) = block;
                    end
                end
            end
        end
        ValidAreaBeforeMask_km2(iscan) = ...
            n_valid_before*pixel_area_m2/1e6;
        QCMaskedArea_km2(iscan) = ...
            n_newly_masked*pixel_area_m2/1e6;
        fprintf('  ALS QC scan %02d: %d polygons, %.4f km^2 ', ...
            scan_idx,NQCMaskPolygons(iscan),QCMaskedArea_km2(iscan));
        fprintf('removed from %.4f km^2 valid area.\n', ...
            ValidAreaBeforeMask_km2(iscan));

        % Actual finite area in the colocated grid for coverage QC.
        dx_area = median(abs(diff(x)),'omitnan');
        dy_area = median(abs(diff(y)),'omitnan');
        ValidArea_km2(iscan) = nnz(isfinite(Z)) * ...
            dx_area * dy_area / 1e6;

        % =================================================
        % CHECK GRID
        % =================================================

        if ...
                size(Z,2) ~= numel(x) || ...
                size(Z,1) ~= numel(y)

            error( ...
                ['Grid dimensions do not match for scan %d.\n' ...
                 'size(Z) = %d x %d\n' ...
                 'length(y) = %d\n' ...
                 'length(x) = %d'], ...
                scan_idx, ...
                size(Z,1), ...
                size(Z,2), ...
                numel(y), ...
                numel(x));

        end

        % =================================================
        % ENSURE INCREASING COORDINATES
        % =================================================

        if x(2) < x(1)

            x = ...
                fliplr(x);

            Z = ...
                fliplr(Z);

        end

        if y(2) < y(1)

            y = ...
                flipud(y);

            Z = ...
                flipud(Z);

        end

        % =================================================
        % MODAL FREEBOARD: SAVED FULL ALS SCAN, NOT REGIONAL HISTOGRAM
        % =================================================
        mode_row=find(FullScanModeTable.ScanIndex==scan_idx);
        assert(numel(mode_row)==1 && ...
            dateshift(scan_time(1),'start','day')== ...
                FullScanModeTable.Date(mode_row), ...
            'Whole-scan mode lookup failed for ALS scan %d.',scan_idx);
        modal_freeboard=FullScanModeTable.ModalFreeboard_m(mode_row);
        assert(isfinite(modal_freeboard), ...
            'No finite whole-scan mode for scan %d.',scan_idx);

        detection_level = ...
            modal_freeboard + ...
            ridge_detection_offset;

        fixed_width_level = ...
            modal_freeboard + ...
            ridge_width_offset;

        % =================================================
        % INTERPOLANT
        % =================================================

        F = ...
            griddedInterpolant( ...
            {y,x}, ...
            Z, ...
            'linear', ...
            'none');
        clear Z

        fprintf('\n');
        fprintf('============================================================\n');
        fprintf('SCAN %02d / %02d\n', ...
            iscan, ...
            nScans);

        fprintf( ...
            'Date: %s\n', ...
            datestr(scan_time,'yyyy-mm-dd'));

        fprintf( ...
            'Modal freeboard: %.3f m\n', ...
            modal_freeboard);

        fprintf('============================================================\n');

        % =================================================
        % MAP CORNERS
        % =================================================

        x_corners = ...
            [ ...
            min(x), ...
            max(x), ...
            max(x), ...
            min(x)];

        y_corners = ...
            [ ...
            min(y), ...
            min(y), ...
            max(y), ...
            max(y)];

        % =================================================
        % LOOP THROUGH DIRECTIONS
        % =================================================

        for ia = 1:nAngles

            theta_deg = ...
                transect_angles_deg(ia);

            theta = ...
                deg2rad(theta_deg);

            c = ...
                cos(theta);

            s = ...
                sin(theta);

            % =============================================
            % ROTATED COORDINATE LIMITS
            % =============================================

            u_corners = ...
                x_corners*c + ...
                y_corners*s;

            v_corners = ...
                -x_corners*s + ...
                y_corners*c;

            u_min = ...
                min(u_corners);

            u_max = ...
                max(u_corners);

            v_min = ...
                min(v_corners);

            v_max = ...
                max(v_corners);

            u = ...
                u_min: ...
                profile_sampling_m: ...
                u_max;

            v_positions = ...
                v_min: ...
                transect_spacing_m: ...
                v_max;

            nTransects = ...
                numel(v_positions);

            row_out = ...
                row_out + 1;

            fprintf( ...
                '  Angle %3.0f deg: ', ...
                theta_deg);

            tic

            % =============================================
            % STORAGE FOR THIS DIRECTION
            % =============================================

            ridge_height = [];

            ridge_width_fixed = [];

            % Local crest coordinates of paired morphology crossings.
            ridge_crest_x = [];
            ridge_crest_y = [];

            ridge_width_half = [];

            ridge_roughness = [];

            ridge_spacing = [];

            total_valid_length_m = 0;
            % Each cell stores [v, first u, last u] of accepted segments.
            valid_segments = repmat({zeros(0,3)},nTransects,1);

            total_sail_length_m = 0;

            total_detected_ridges = 0;

            total_morphology_ridges = 0;
            density_second_moment_numerator = 0;

            % =============================================
            % BATCHES
            % =============================================

            batch_start = ...
                1: ...
                transect_batch_size: ...
                nTransects;

            for ibatch = 1:numel(batch_start)

                i1 = ...
                    batch_start(ibatch);

                i2 = ...
                    min( ...
                    i1 + transect_batch_size - 1, ...
                    nTransects);

                v_batch = ...
                    v_positions(i1:i2)';

                % =========================================
                % QUERY MANY TRANSECTS AT ONCE
                % =========================================

                Xq = ...
                    c.*u - ...
                    s.*v_batch;

                Yq = ...
                    s.*u + ...
                    c.*v_batch;

                if abs(c) < 1e-10

                    profiles_batch = ...
                        F(Yq',Xq')';

                else

                    profiles_batch = ...
                        F(Yq,Xq);

                end

                clear Xq Yq

                % =========================================
                % LOOP THROUGH PROFILES
                % =========================================

                for ir = 1:size(profiles_batch,1)

                    profile = ...
                        profiles_batch(ir,:);

                    coord = ...
                        u;

                    profile_valid_length_m = 0;
                    profile_ridge_count = 0;

                    good = ...
                        isfinite(profile);

                    if sum(good) < 5
                        continue
                    end

                    % =====================================
                    % SPLIT INTO CONTINUOUS VALID SEGMENTS
                    % =====================================

                    good_idx = ...
                        find(good);

                    breaks = ...
                        [ ...
                        1, ...
                        find(diff(good_idx) > 1)+1, ...
                        numel(good_idx)+1];

                    segment_rows = zeros(numel(breaks)-1,3);
                    n_saved_segments = 0;
                    for iseg = 1:numel(breaks)-1

                        ii = ...
                            good_idx( ...
                            breaks(iseg): ...
                            breaks(iseg+1)-1);

                        if numel(ii) < 5
                            continue
                        end

                        xx = ...
                            coord(ii);

                        zz = ...
                            profile(ii);

                        segment_length = ...
                            max(xx)-min(xx);

                        if ...
                                ~isfinite(segment_length) || ...
                                segment_length < ...
                                minimum_profile_segment_m

                            continue

                        end

                        % =================================
                        % ALL VALID LENGTH COUNTS
                        %
                        % This happens BEFORE ridge
                        % detection, so zero-ridge and
                        % one-ridge segments are included.
                        % =================================

                        n_saved_segments = n_saved_segments+1;
                        segment_rows(n_saved_segments,:) = ...
                            [v_batch(ir),xx(1),xx(end)];
                        total_valid_length_m = ...
                            total_valid_length_m + ...
                            segment_length;

                        profile_valid_length_m = ...
                            profile_valid_length_m + segment_length;

                        % =================================
                        % LOCAL MAXIMA
                        % =================================

                        % A segment with no sample at the inclusive detection
                        % threshold cannot contribute any accepted peak.
                        if ~any(zz >= detection_level)
                            continue
                        end
                        [pks,locs] = ...
                            findpeaks( ...
                            zz, ...
                            xx);

                        if isempty(pks)
                            continue
                        end

                        % =================================
                        % GLOBAL MODAL HEIGHT THRESHOLD
                        % =================================

                        keep = ...
                            pks >= detection_level;

                        pks = ...
                            pks(keep);

                        locs = ...
                            locs(keep);

                        if isempty(pks)
                            continue
                        end

                        % =================================
                        % PEAK INDICES
                        % =================================

                        % The finite segment is on the original regular grid.
                        % Map peak coordinates directly, checking exact equality.
                        % Use the nearest-index search if the direct index is not exact.
                        peak_idx_local = round((locs-xx(1))/profile_sampling_m)+1;
                        if any(peak_idx_local<1 | peak_idx_local>numel(xx)) || ...
                                ~isequal(xx(peak_idx_local),locs)
                            peak_idx_local = nan(size(locs));
                            for ip = 1:numel(locs)
                                [~,peak_idx_local(ip)] = min(abs(xx-locs(ip)));
                            end
                        end

                        % =================================
                        % RAYLEIGH MERGING
                        % =================================

                        [pks,locs,peak_idx_local] = ...
                            merge_peaks_rayleigh_modal( ...
                            pks, ...
                            locs, ...
                            peak_idx_local, ...
                            zz, ...
                            modal_freeboard);

                        if isempty(pks)
                            continue
                        end

                        % =================================
                        % RIDGE COUNT
                        % =================================

                        total_detected_ridges = ...
                            total_detected_ridges + ...
                            numel(locs);

                        profile_ridge_count = ...
                            profile_ridge_count + numel(locs);

                        % =================================
                        % CONVENTIONAL PEAK-TO-PEAK SPACING
                        %
                        % Diagnostic only.
                        % =================================

                        if numel(locs) >= 2

                            ds = ...
                                diff( ...
                                sort(locs(:)));

                            ridge_spacing = ...
                                [ ...
                                ridge_spacing; ...
                                ds];

                        end

                        % =================================
                        % SAIL INTERVALS FOR THIS SEGMENT
                        % =================================

                        sail_intervals = [];

                        % =================================
                        % MORPHOLOGY
                        % =================================

                        for ip = 1:numel(pks)

                            local_idx = ...
                                peak_idx_local(ip);

                            global_idx = ...
                                ii(local_idx);

                            crest_z = ...
                                profile(global_idx);

                            H = ...
                                crest_z - ...
                                modal_freeboard;

                            if ...
                                    ~isfinite(H) || ...
                                    H < ridge_detection_offset

                                continue

                            end

                            % =============================
                            % FIXED WIDTH:
                            % MODE + 0.45 m
                            % =============================

                            [left_fixed,right_fixed] = ...
                                profile_threshold_edges( ...
                                profile, ...
                                coord, ...
                                global_idx, ...
                                fixed_width_level);

                            if ...
                                    ~isfinite(left_fixed) || ...
                                    ~isfinite(right_fixed)

                                continue

                            end

                            W_fixed = ...
                                right_fixed - ...
                                left_fixed;

                            if ...
                                    W_fixed < minimum_width_m || ...
                                    W_fixed > maximum_width_m

                                continue

                            end

                            % =============================
                            % STORE HEIGHT AND FIXED WIDTH
                            %
                            % These do NOT depend on whether
                            % roughness succeeds.
                            % =============================

                            ridge_height(end+1,1) = ...
                                H;

                            ridge_width_fixed(end+1,1) = ...
                                W_fixed;

                            % Transform crossing from rotated (u,v)
                            % back to original (x,y) coordinates.
                            ridge_crest_x(end+1,1) = ...
                                c*coord(global_idx)-s*v_batch(ir);
                            ridge_crest_y(end+1,1) = ...
                                s*coord(global_idx)+c*v_batch(ir);

                            total_morphology_ridges = ...
                                total_morphology_ridges + ...
                                1;

                            % =============================
                            % SAIL AREA
                            %
                            % Valid fixed-width ridge always
                            % contributes to sail coverage.
                            % =============================

                            sail_intervals(end+1,:) = ...
                                [ ...
                                left_fixed, ...
                                right_fixed];

                            % =============================
                            % HALF-HEIGHT WIDTH
                            % =============================

                            half_height_level = ...
                                modal_freeboard + ...
                                0.5 * ...
                                (crest_z-modal_freeboard);

                            [left_half,right_half] = ...
                                profile_threshold_edges( ...
                                profile, ...
                                coord, ...
                                global_idx, ...
                                half_height_level);

                            if ...
                                    isfinite(left_half) && ...
                                    isfinite(right_half)

                                W_half = ...
                                    right_half - ...
                                    left_half;

                                if ...
                                        W_half >= minimum_width_m && ...
                                        W_half <= maximum_width_m

                                    ridge_width_half(end+1,1) = ...
                                        W_half;

                                end

                            end

                            % =============================
                            % ROUGHNESS
                            % =============================

                            % Only a small neighborhood can pass the original
                            % distance mask. Keep one extra sample on each side
                            % and retain the original mask, detrending and percentiles.
                            iRough = max(1,global_idx-roughness_radius_samples): ...
                                min(numel(profile),global_idx+roughness_radius_samples);
                            R = local_profile_roughness( ...
                                profile(iRough),coord(iRough),locs(ip), ...
                                roughness_half_width_m,roughness_detrend_scale_m);

                            if isfinite(R)

                                ridge_roughness(end+1,1) = ...
                                    R;

                            end

                        end

                        % =================================
                        % UNIQUE SAIL LENGTH
                        %
                        % Merge overlapping fixed-width
                        % intervals to avoid double counting.
                        % =================================

                        if ~isempty(sail_intervals)

                            merged_intervals = ...
                                merge_intervals( ...
                                sail_intervals);

                            total_sail_length_m = ...
                                total_sail_length_m + ...
                                sum( ...
                                merged_intervals(:,2) - ...
                                merged_intervals(:,1));

                        end

                    end

                    valid_segments{i1+ir-1} = ...
                        segment_rows(1:n_saved_segments,:);
                    % Include profiles with zero detected ridges.
                    if profile_valid_length_m > 0
                        L_profile_km = profile_valid_length_m/1000;
                        density_second_moment_numerator = ...
                            density_second_moment_numerator + ...
                            profile_ridge_count^2/L_profile_km;
                    end

                end

                clear profiles_batch

            end

            ValidSegmentsByDirection{row_out} = vertcat(valid_segments{:});
            clear valid_segments
            DensityCountSqOverLength(row_out) = ...
                density_second_moment_numerator;

            % =============================================
            % SAVE BASIC INFORMATION
            % =============================================

            ScanIndex(row_out) = ...
                scan_idx;

            Date(row_out) = ...
                scan_time;

            Angle_deg(row_out) = ...
                theta_deg;

            ModalFreeboard(row_out) = ...
                modal_freeboard;

            NDetectedRidges(row_out) = ...
                total_detected_ridges;

            NMorphologyRidges(row_out) = ...
                numel(ridge_height);

            NHalfWidths(row_out) = ...
                numel(ridge_width_half);

            NRoughness(row_out) = ...
                numel(ridge_roughness);

            TransectLength_km(row_out) = ...
                total_valid_length_m/1000;

            % =============================================
            % REGIONAL RIDGE DENSITY
            %
            % ALL valid profile length is included.
            % =============================================

            if total_valid_length_m > 0

                RidgeDensity_km(row_out) = ...
                    total_detected_ridges / ...
                    (total_valid_length_m/1000);

            end

            % =============================================
            % CHARACTERISTIC REGIONAL SPACING
            %
            % Exact inverse of ridge density.
            % =============================================

            if ...
                    isfinite(RidgeDensity_km(row_out)) && ...
                    RidgeDensity_km(row_out) > 0

                CharacteristicSpacing_m(row_out) = ...
                    1000 / ...
                    RidgeDensity_km(row_out);

            end

            % =============================================
            % CONVENTIONAL PEAK-TO-PEAK SPACING
            % =============================================

            spacing_valid = ...
                ridge_spacing( ...
                isfinite(ridge_spacing));

            NSpacingPairs(row_out) = ...
                numel(spacing_valid);

            if ~isempty(spacing_valid)

                PeakToPeakSpacingMean_m(row_out) = ...
                    mean(spacing_valid);

                PeakToPeakSpacingMedian_m(row_out) = ...
                    median(spacing_valid);

                PeakToPeakSpacingSum_m(row_out) = ...
                    sum(spacing_valid);

            else

                PeakToPeakSpacingSum_m(row_out) = ...
                    0;

            end

            % =============================================
            % HEIGHT
            % =============================================

            h_valid = ...
                ridge_height( ...
                isfinite(ridge_height));

            if ~isempty(h_valid)

                HeightMean_m(row_out) = ...
                    mean(h_valid);

                HeightSum_m(row_out) = ...
                    sum(h_valid);
                HeightSumSq_m2(row_out) = sum(h_valid.^2);

            else

                HeightSum_m(row_out) = ...
                    0;

            end

            % =============================================
            % FIXED WIDTH
            % =============================================

            wf_valid = ...
                ridge_width_fixed( ...
                isfinite(ridge_width_fixed));

            if ~isempty(wf_valid)

                WidthFixedMean_m(row_out) = ...
                    mean(wf_valid);

                WidthFixedSum_m(row_out) = ...
                    sum(wf_valid);
                WidthFixedSumSq_m2(row_out) = sum(wf_valid.^2);

            else

                WidthFixedSum_m(row_out) = ...
                    0;

            end

            % =============================================
            % HALF-HEIGHT WIDTH
            % =============================================

            wh_valid = ...
                ridge_width_half( ...
                isfinite(ridge_width_half));

            if ~isempty(wh_valid)

                WidthHalfMean_m(row_out) = ...
                    mean(wh_valid);

                WidthHalfSum_m(row_out) = ...
                    sum(wh_valid);

            else

                WidthHalfSum_m(row_out) = ...
                    0;

            end

            % =============================================
            % ROUGHNESS
            % =============================================

            r_valid = ...
                ridge_roughness( ...
                isfinite(ridge_roughness));

            if ~isempty(r_valid)

                RoughnessMean_m(row_out) = ...
                    mean(r_valid);

                RoughnessSum_m(row_out) = ...
                    sum(r_valid);

            else

                RoughnessSum_m(row_out) = ...
                    0;

            end

            % =============================================
            % SAIL AREAL FRACTION
            % =============================================

            SailLength_m(row_out) = ...
                total_sail_length_m;

            if total_valid_length_m > 0

                SailArealFraction_percent(row_out) = ...
                    100 * ...
                    total_sail_length_m / ...
                    total_valid_length_m;

            end

            % Keep every accepted paired W,H crossing (not unique ridges).
            nCross = numel(ridge_height);
            if nCross > 0
                CrossingByDirection{row_out} = table( ...
                    repmat(scan_idx,nCross,1), ...
                    repmat(scan_time,nCross,1), ...
                    repmat(theta_deg,nCross,1), ...
                    ridge_crest_x,ridge_crest_y, ...
                    ridge_width_fixed,ridge_height, ...
                    ridge_width_fixed./ridge_height, ...
                    'VariableNames',{'ScanIndex','Date','Angle_deg', ...
                    'CrestX_m','CrestY_m','WidthFixed_m','Height_m','WH'});
            end

            elapsed_angle = ...
                toc;

            fprintf( ...
                ['density %.2f km^-1, char spacing %.1f m, ' ...
                 'peak-peak %.1f m, width %.2f m, ' ...
                 'sail %.2f %%, %.1f s\n'], ...
                RidgeDensity_km(row_out), ...
                CharacteristicSpacing_m(row_out), ...
                PeakToPeakSpacingMean_m(row_out), ...
                WidthFixedMean_m(row_out), ...
                SailArealFraction_percent(row_out), ...
                elapsed_angle);

        end
        clear F  % Release this scan before opening the next one.

    end

    % =====================================================
    % REMOVE UNUSED PREALLOCATED ROWS
    % =====================================================

    used = ...
        1:row_out;

    ScanIndex = ...
        ScanIndex(used);

    Date = ...
        Date(used);

    Angle_deg = ...
        Angle_deg(used);

    ModalFreeboard = ...
        ModalFreeboard(used);

    NDetectedRidges = ...
        NDetectedRidges(used);

    NMorphologyRidges = ...
        NMorphologyRidges(used);

    NHalfWidths = ...
        NHalfWidths(used);

    NRoughness = ...
        NRoughness(used);

    NSpacingPairs = ...
        NSpacingPairs(used);

    TransectLength_km = ...
        TransectLength_km(used);

    RidgeDensity_km = ...
        RidgeDensity_km(used);

    CharacteristicSpacing_m = ...
        CharacteristicSpacing_m(used);

    PeakToPeakSpacingMean_m = ...
        PeakToPeakSpacingMean_m(used);

    PeakToPeakSpacingMedian_m = ...
        PeakToPeakSpacingMedian_m(used);

    PeakToPeakSpacingSum_m = ...
        PeakToPeakSpacingSum_m(used);

    HeightMean_m = ...
        HeightMean_m(used);

    HeightSum_m = ...
        HeightSum_m(used);

    WidthFixedMean_m = ...
        WidthFixedMean_m(used);

    WidthFixedSum_m = ...
        WidthFixedSum_m(used);

    WidthHalfMean_m = ...
        WidthHalfMean_m(used);

    WidthHalfSum_m = ...
        WidthHalfSum_m(used);

    RoughnessMean_m = ...
        RoughnessMean_m(used);

    RoughnessSum_m = ...
        RoughnessSum_m(used);

    SailArealFraction_percent = ...
        SailArealFraction_percent(used);

    SailLength_m = ...
        SailLength_m(used);

    HeightSumSq_m2 = HeightSumSq_m2(used);
    WidthFixedSumSq_m2 = WidthFixedSumSq_m2(used);
    DensityCountSqOverLength = DensityCountSqOverLength(used);

    % =====================================================
    % DIRECTIONAL TABLE
    % =====================================================

    DirectionalStats = ...
        table( ...
        ScanIndex, ...
        Date, ...
        Angle_deg, ...
        ModalFreeboard, ...
        NDetectedRidges, ...
        NMorphologyRidges, ...
        NHalfWidths, ...
        NRoughness, ...
        NSpacingPairs, ...
        TransectLength_km, ...
        RidgeDensity_km, ...
        CharacteristicSpacing_m, ...
        PeakToPeakSpacingMean_m, ...
        PeakToPeakSpacingMedian_m, ...
        PeakToPeakSpacingSum_m, ...
        HeightMean_m, ...
        HeightSum_m, ...
        WidthFixedMean_m, ...
        WidthFixedSum_m, ...
        WidthHalfMean_m, ...
        WidthHalfSum_m, ...
        RoughnessMean_m, ...
        RoughnessSum_m, ...
        SailArealFraction_percent, ...
        SailLength_m);

    % Append fields without altering original column ordering.
    DirectionalStats.HeightSumSq_m2 = HeightSumSq_m2;
    DirectionalStats.WidthFixedSumSq_m2 = WidthFixedSumSq_m2;
    DirectionalStats.DensityCountSqOverLength = DensityCountSqOverLength;

    % =====================================================
    % BUILD POOLED SCAN SUMMARY
    % =====================================================

    ScanSummary = ...
        build_scan_summary_pooled( ...
        DirectionalStats, ...
        scan_indices);

    % Append pooled SDs without modifying existing summary columns.
    [density_sd, width_sd, height_sd] = ...
        calculate_pooled_sd(DirectionalStats,ScanSummary);
    ScanSummary.RidgeDensityStd_km = density_sd;
    ScanSummary.WidthFixedStd_m = width_sd;
    ScanSummary.HeightStd_m = height_sd;
    ScanSummary.ValidArea_km2 = ValidArea_km2;
    ScanSummary.ValidAreaBeforeMask_km2 = ValidAreaBeforeMask_km2;
    ScanSummary.QCMaskedArea_km2 = QCMaskedArea_km2;
    ScanSummary.NQCMaskPolygons = NQCMaskPolygons;

    % Build one reusable table of accepted profile crossings.
    nonempty = ~cellfun(@isempty,CrossingByDirection);
    if ~any(nonempty)
        error('No valid regional ridge crossings were detected.');
    end
    CrossingStats = vertcat(CrossingByDirection{nonempty});
    CrossingStats.SeasonTime_100d = ...
        days(CrossingStats.Date-season_start)/100;

    % Regional morphology distributions, pooled across all directions.
    nS = height(ScanSummary);
    WHMean = nan(nS,1);
    WHMedian = nan(nS,1);
    WHP10 = nan(nS,1);
    WHP90 = nan(nS,1);
    WHHighPercent = nan(nS,1);
    NarrowWidthPercent = nan(nS,1);
    BroadWidthPercent = nan(nS,1);
    MorphologyCrossings = zeros(nS,1);
    for i = 1:nS
        take = CrossingStats.ScanIndex == ScanSummary.ScanIndex(i);
        W = CrossingStats.WidthFixed_m(take);
        Q = CrossingStats.WH(take);
        keep = isfinite(W) & isfinite(Q) & Q > 0;
        W = W(keep); Q = Q(keep);
        MorphologyCrossings(i) = numel(Q);
        if isempty(Q), continue, end
        WHMean(i) = mean(Q);
        WHMedian(i) = median(Q);
        WHP10(i) = prctile(Q,10);
        WHP90(i) = prctile(Q,90);
        WHHighPercent(i) = 100*mean(Q > WH_group_split);
        NarrowWidthPercent(i) = 100*mean(W < width_narrow_threshold_m);
        BroadWidthPercent(i) = 100*mean(W >= width_broad_threshold_m);
    end
    ScanSummary.MorphologyCrossings = MorphologyCrossings;
    ScanSummary.WHMean = WHMean;
    ScanSummary.WHMedian = WHMedian;
    ScanSummary.WHP10 = WHP10;
    ScanSummary.WHP90 = WHP90;
    ScanSummary.WHHighPercent = WHHighPercent;
    ScanSummary.NarrowWidthPercent = NarrowWidthPercent;
    ScanSummary.BroadWidthPercent = BroadWidthPercent;
    ScanSummary.SeasonTime_100d = ...
        days(ScanSummary.Date-season_start)/100;

    % Directional W/H summaries for the optional orientation test.
    nDir = height(DirectionalStats);
    dir_WH_mean = nan(nDir,1);
    dir_WH_median = nan(nDir,1);
    for j = 1:nDir
        take = CrossingStats.ScanIndex == DirectionalStats.ScanIndex(j) & ...
            CrossingStats.Angle_deg == DirectionalStats.Angle_deg(j);
        q = CrossingStats.WH(take);
        q = q(isfinite(q) & q > 0);
        if isempty(q), continue, end
        dir_WH_mean(j) = mean(q);
        dir_WH_median(j) = median(q);
    end
    DirectionalStats.WHMean = dir_WH_mean;
    DirectionalStats.WHMedian = dir_WH_median;

    % =====================================================
    % SAVE STATISTICS
    % =====================================================

    % Fingerprint the exact A03 files and segment definition.
    ValidSegmentCache = struct;
    ValidSegmentCache.ScanAngle = [DirectionalStats.ScanIndex DirectionalStats.Angle_deg];
    ValidSegmentCache.Segments = ValidSegmentsByDirection(used);
    ValidSegmentCache.ALSNames = {files.name};
    ValidSegmentCache.ALSBytes = [files.bytes];
    ValidSegmentCache.ALSModified = [files.datenum];
    ValidSegmentCache.MinimumSegment_m = minimum_profile_segment_m;
    ValidSegmentCache.TransectSpacing_m = transect_spacing_m;
    ValidSegmentCache.ProfileSampling_m = profile_sampling_m;
    clear ValidSegmentsByDirection

    save( ...
        statistics_file, ...
        'DirectionalStats', ...
        'ScanSummary', ...
        'CrossingStats', ...
        'ValidSegmentCache','minimum_profile_segment_m', ...
        'QCMasks','qc_mask_file', ...
        'FullScanModeTable','FullScanModeSettings', ...
        'scan_selection_mode', ...
        'width_narrow_threshold_m','width_broad_threshold_m', ...
        'WH_group_split','season_start', ...
        'scan_indices', ...
        'transect_angles_deg', ...
        'transect_spacing_m', ...
        'profile_sampling_m', ...
        'transect_batch_size', ...
        'ridge_detection_offset', ...
        'ridge_width_offset', ...
        'roughness_half_width_m', ...
        'roughness_detrend_scale_m');

    writetable( ...
        ScanSummary, ...
        summary_csv_file);

    fprintf('\n');
    fprintf('Saved statistics:\n%s\n', ...
        statistics_file);

    fprintf('\n');
    fprintf('Saved summary CSV:\n%s\n', ...
        summary_csv_file);
    fprintf('Stored %d accepted crossings in CrossingStats.\n', ...
        height(CrossingStats));

else

    % =====================================================
    % LOAD EXISTING STATISTICS
    % =====================================================

    load( ...
        statistics_file, ...
        'DirectionalStats', ...
        'ScanSummary', ...
        'CrossingStats', ...
        'scan_indices', ...
        'transect_angles_deg');

end

% =========================================================
% SNOW-MODEL RELEVANT SUMMARY (NO ALS REPROCESSING)
%
% Published tracked-ridge W/H training-domain limits are used
% here as a diagnostic, not as a validation of regional snow.
% Regional crossings have different W/H measurement geometry.
% Predictions are formal model outputs, NOT measured regional
% snow accumulation or calibrated regional snow depth.
% =========================================================

model_WH_range = [2.420 21.086];
model_beta = [-13.50 7.98 2.12]; % intercept, 100-day time, W/H
nS = height(ScanSummary);
WHInRangePercent = nan(nS,1);
WHOutsideRangePercent = nan(nS,1);
ModelOutputMean_cm = nan(nS,1);
ModelOutputMedian_cm = nan(nS,1);
ModelOutputP10_cm = nan(nS,1);
ModelOutputP90_cm = nan(nS,1);
ModelOutputN = zeros(nS,1);
for i = 1:nS
    take = CrossingStats.ScanIndex == ScanSummary.ScanIndex(i);
    q = CrossingStats.WH(take);
    q = q(isfinite(q) & q > 0);
    if isempty(q) || isnat(ScanSummary.Date(i))
        continue
    end
    in_domain = q >= model_WH_range(1) & q <= model_WH_range(2);
    WHInRangePercent(i) = 100*mean(in_domain);
    WHOutsideRangePercent(i) = 100*(1-mean(in_domain));
    if ~any(in_domain)
        continue
    end
    tt = days(ScanSummary.Date(i)-season_start)/100;
    s = model_beta(1) + model_beta(2)*tt + model_beta(3)*q(in_domain);
    ModelOutputN(i) = numel(s);
    ModelOutputMean_cm(i) = mean(s);
    ModelOutputMedian_cm(i) = median(s);
    ModelOutputP10_cm(i) = prctile(s,10);
    ModelOutputP90_cm(i) = prctile(s,90);
end
ScanSummary.WHInRangePercent = WHInRangePercent;
ScanSummary.WHOutsideRangePercent = WHOutsideRangePercent;
ScanSummary.ModelOutputMean_cm = ModelOutputMean_cm;
ScanSummary.ModelOutputMedian_cm = ModelOutputMedian_cm;
ScanSummary.ModelOutputP10_cm = ModelOutputP10_cm;
ScanSummary.ModelOutputP90_cm = ModelOutputP90_cm;
ScanSummary.ModelOutputN = ModelOutputN;

% Append only new/revised derived fields to the existing complete MAT
% file; no expensive directional ALS detection is repeated.
save(statistics_file,'ScanSummary','model_WH_range', ...
    'model_beta','-append');
writetable(ScanSummary,summary_csv_file);

fprintf('\n============================================================\n');
fprintf('REGIONAL MORPHOLOGY / SNOW-PREDICTOR SUMMARY\n');
fprintf('============================================================\n');
fprintf('Date         Crossings  Density   Width  Height  W/Hmed  P10-P90      W/H>9.57  InRange   W>=20  Model*\n');
fprintf('                         km^-1       m       m                             %%         %%       %%      cm\n');
for i = 1:height(ScanSummary)
    fprintf('%s %8d %8.2f %7.2f %7.2f %7.2f %4.1f-%4.1f %9.1f %8.1f %7.1f %7.1f\n', ...
        datestr(ScanSummary.Date(i),'yyyy-mm-dd'), ...
        ScanSummary.MorphologyCrossings(i), ...
        ScanSummary.RidgeDensity_km(i), ...
        ScanSummary.WidthFixedMean_m(i), ...
        ScanSummary.HeightMean_m(i), ...
        ScanSummary.WHMedian(i),ScanSummary.WHP10(i), ...
        ScanSummary.WHP90(i),ScanSummary.WHHighPercent(i), ...
        ScanSummary.WHInRangePercent(i), ...
        ScanSummary.BroadWidthPercent(i), ...
        ScanSummary.ModelOutputMedian_cm(i));
end
fprintf('\n* Model column is an illustrative output of the 40-ridge\n');
fprintf('  calendar-time + W/H regression, restricted to W/H %.2f-%.2f.\n', ...
    model_WH_range);
fprintf('  It is NOT a measurement or independently validated regional snow depth.\n');
fprintf('  Multiple directions sample the same physical ridges repeatedly.\n');
fprintf('Statistics saved: %s\n',statistics_file);

% =========================================================
% PLOTS
% =========================================================
% This script does processing and saves statistics only.
% Run a2_plot_regional_statistics.m to plot snow-relevant
% regional W/H and model diagnostics without reprocessing ALS.
fprintf('\nNext: run regional_minimum_width_core.m\n');

% =========================================================
% LOCAL FUNCTIONS
% =========================================================

function [pks_out,locs_out,idx_out] = ...
    merge_peaks_rayleigh_modal( ...
    pks, ...
    locs, ...
    peak_idx, ...
    profile, ...
    z_mode)

    pks = ...
        pks(:)';

    locs = ...
        locs(:)';

    peak_idx = ...
        peak_idx(:)';

    n = ...
        numel(pks);

    if n <= 1

        pks_out = ...
            pks;

        locs_out = ...
            locs;

        idx_out = ...
            peak_idx;

        return

    end

    keep = ...
        true(1,n);

    i = 1;

    while i <= n

        group = i;

        j = i;

        while j < n

            idx1 = ...
                peak_idx(j);

            idx2 = ...
                peak_idx(j+1);

            if idx2 <= idx1
                break
            end

            H1 = ...
                pks(j);

            H2 = ...
                pks(j+1);

            valley = ...
                min( ...
                profile(idx1:idx2), ...
                [], ...
                'omitnan');

            half1 = ...
                z_mode + ...
                0.5*(H1-z_mode);

            half2 = ...
                z_mode + ...
                0.5*(H2-z_mode);

            cutoff = ...
                min( ...
                half1, ...
                half2);

            if ...
                    isfinite(valley) && ...
                    valley > cutoff

                group = ...
                    [group j+1];

                j = ...
                    j+1;

            else

                break

            end

        end

        if numel(group) > 1

            [~,itall] = ...
                max( ...
                pks(group));

            tallest_idx = ...
                group(itall);

            remove_idx = ...
                group( ...
                group ~= tallest_idx);

            keep(remove_idx) = ...
                false;

        end

        i = ...
            group(end)+1;

    end

    pks_out = ...
        pks(keep);

    locs_out = ...
        locs(keep);

    idx_out = ...
        peak_idx(keep);

end


function [left_edge,right_edge] = ...
    profile_threshold_edges( ...
    profile, ...
    coord, ...
    iCenter, ...
    threshold)

    left_edge = NaN;

    right_edge = NaN;

    if ...
            iCenter < 1 || ...
            iCenter > numel(profile) || ...
            ~isfinite(profile(iCenter)) || ...
            profile(iCenter) <= threshold

        return

    end

    il = ...
        iCenter;

    while il > 1

        if ~isfinite(profile(il-1))
            return
        end

        if profile(il-1) <= threshold
            break
        end

        il = ...
            il-1;

    end

    if ...
            il > 1 && ...
            profile(il-1) <= threshold && ...
            profile(il) > threshold

        left_edge = ...
            linear_crossing( ...
            coord(il-1), ...
            profile(il-1), ...
            coord(il), ...
            profile(il), ...
            threshold);

    end

    ir = ...
        iCenter;

    while ir < numel(profile)

        if ~isfinite(profile(ir+1))
            return
        end

        if profile(ir+1) <= threshold
            break
        end

        ir = ...
            ir+1;

    end

    if ...
            ir < numel(profile) && ...
            profile(ir) > threshold && ...
            profile(ir+1) <= threshold

        right_edge = ...
            linear_crossing( ...
            coord(ir), ...
            profile(ir), ...
            coord(ir+1), ...
            profile(ir+1), ...
            threshold);

    end

end


function xc = ...
    linear_crossing( ...
    x1,z1,x2,z2,zLevel)

    if ...
            ~all(isfinite([x1 z1 x2 z2])) || ...
            z2 == z1

        xc = NaN;

        return

    end

    f = ...
        (zLevel-z1) / ...
        (z2-z1);

    xc = ...
        x1 + ...
        f*(x2-x1);

end


function R = ...
    local_profile_roughness( ...
    profile, ...
    coord, ...
    crest_coord, ...
    half_width_m, ...
    detrend_scale_m)

    R = NaN;

    use = ...
        isfinite(profile) & ...
        isfinite(coord) & ...
        abs(coord-crest_coord) <= half_width_m;

    if sum(use) < 10
        return
    end

    xx = ...
        coord(use);

    zz = ...
        profile(use);

    dx_local = ...
        median( ...
        abs(diff(xx)), ...
        'omitnan');

    if ...
            ~isfinite(dx_local) || ...
            dx_local <= 0

        return

    end

    window_n = ...
        max( ...
        3, ...
        round( ...
        detrend_scale_m/dx_local));

    background = ...
        movmean( ...
        zz, ...
        window_n, ...
        'omitnan');

    residual = ...
        zz-background;

    residual = ...
        residual( ...
        isfinite(residual));

    if numel(residual) < 10
        return
    end

    limits = prctile(residual,[5 95]);
    R = limits(2)-limits(1);

end


function merged = ...
    merge_intervals( ...
    intervals)

    if isempty(intervals)

        merged = ...
            zeros(0,2);

        return

    end

    intervals = ...
        sortrows( ...
        intervals, ...
        1);

    merged = ...
        intervals(1,:);

    for i = 2:size(intervals,1)

        current = ...
            intervals(i,:);

        if current(1) <= merged(end,2)

            merged(end,2) = ...
                max( ...
                merged(end,2), ...
                current(2));

        else

            merged(end+1,:) = ...
                current;

        end

    end

end


function ScanSummary = ...
    build_scan_summary_pooled( ...
    T, ...
    scan_indices)

    nScans = ...
        numel(scan_indices);

    ScanIndex = ...
        scan_indices(:);

    Date = ...
        NaT(nScans,1);

    RidgeDensity_km = ...
        nan(nScans,1);

    RidgeDensityMin_km = ...
        nan(nScans,1);

    RidgeDensityMax_km = ...
        nan(nScans,1);

    CharacteristicSpacing_m = ...
        nan(nScans,1);

    CharacteristicSpacingMin_m = ...
        nan(nScans,1);

    CharacteristicSpacingMax_m = ...
        nan(nScans,1);

    PeakToPeakSpacingMean_m = ...
        nan(nScans,1);

    HeightMean_m = ...
        nan(nScans,1);

    HeightMin_m = ...
        nan(nScans,1);

    HeightMax_m = ...
        nan(nScans,1);

    WidthFixedMean_m = ...
        nan(nScans,1);

    WidthFixedMin_m = ...
        nan(nScans,1);

    WidthFixedMax_m = ...
        nan(nScans,1);

    WidthHalfMean_m = ...
        nan(nScans,1);

    WidthHalfMin_m = ...
        nan(nScans,1);

    WidthHalfMax_m = ...
        nan(nScans,1);

    RoughnessMean_m = ...
        nan(nScans,1);

    RoughnessMin_m = ...
        nan(nScans,1);

    RoughnessMax_m = ...
        nan(nScans,1);

    SailAreaMean_percent = ...
        nan(nScans,1);

    SailAreaMin_percent = ...
        nan(nScans,1);

    SailAreaMax_percent = ...
        nan(nScans,1);

    for i = 1:nScans

        use = ...
            T.ScanIndex == scan_indices(i);

        if ~any(use)
            continue
        end

        Ti = ...
            T(use,:);

        Date(i) = ...
            Ti.Date(1);

        % =============================================
        % POOLED RIDGE DENSITY
        %
        % Every valid metre contributes.
        % =============================================

        total_length_km = ...
            sum( ...
            Ti.TransectLength_km, ...
            'omitnan');

        total_ridges = ...
            sum( ...
            Ti.NDetectedRidges, ...
            'omitnan');

        if total_length_km > 0

            RidgeDensity_km(i) = ...
                total_ridges / ...
                total_length_km;

        end

        [RidgeDensityMin_km(i), ...
         RidgeDensityMax_km(i)] = ...
            min_max( ...
            Ti.RidgeDensity_km);

        % =============================================
        % CHARACTERISTIC SPACING
        %
        % Exact reciprocal of pooled density.
        % =============================================

        if ...
                isfinite(RidgeDensity_km(i)) && ...
                RidgeDensity_km(i) > 0

            CharacteristicSpacing_m(i) = ...
                1000 / ...
                RidgeDensity_km(i);

        end

        [CharacteristicSpacingMin_m(i), ...
         CharacteristicSpacingMax_m(i)] = ...
            min_max( ...
            Ti.CharacteristicSpacing_m);

        % =============================================
        % CONVENTIONAL PEAK-TO-PEAK SPACING
        %
        % Pool the actual spacing pairs.
        % =============================================

        total_spacing_pairs = ...
            sum( ...
            Ti.NSpacingPairs, ...
            'omitnan');

        total_spacing_sum = ...
            sum( ...
            Ti.PeakToPeakSpacingSum_m, ...
            'omitnan');

        if total_spacing_pairs > 0

            PeakToPeakSpacingMean_m(i) = ...
                total_spacing_sum / ...
                total_spacing_pairs;

        end

        % =============================================
        % HEIGHT AND FIXED WIDTH
        % =============================================

        nMorph = ...
            sum( ...
            Ti.NMorphologyRidges, ...
            'omitnan');

        if nMorph > 0

            HeightMean_m(i) = ...
                sum( ...
                Ti.HeightSum_m, ...
                'omitnan') / ...
                nMorph;

            WidthFixedMean_m(i) = ...
                sum( ...
                Ti.WidthFixedSum_m, ...
                'omitnan') / ...
                nMorph;

        end

        [HeightMin_m(i), ...
         HeightMax_m(i)] = ...
            min_max( ...
            Ti.HeightMean_m);

        [WidthFixedMin_m(i), ...
         WidthFixedMax_m(i)] = ...
            min_max( ...
            Ti.WidthFixedMean_m);

        % =============================================
        % HALF-HEIGHT WIDTH
        % =============================================

        nHalf = ...
            sum( ...
            Ti.NHalfWidths, ...
            'omitnan');

        if nHalf > 0

            WidthHalfMean_m(i) = ...
                sum( ...
                Ti.WidthHalfSum_m, ...
                'omitnan') / ...
                nHalf;

        end

        [WidthHalfMin_m(i), ...
         WidthHalfMax_m(i)] = ...
            min_max( ...
            Ti.WidthHalfMean_m);

        % =============================================
        % ROUGHNESS
        % =============================================

        nRough = ...
            sum( ...
            Ti.NRoughness, ...
            'omitnan');

        if nRough > 0

            RoughnessMean_m(i) = ...
                sum( ...
                Ti.RoughnessSum_m, ...
                'omitnan') / ...
                nRough;

        end

        [RoughnessMin_m(i), ...
         RoughnessMax_m(i)] = ...
            min_max( ...
            Ti.RoughnessMean_m);

        % =============================================
        % POOLED SAIL AREAL FRACTION
        % =============================================

        total_valid_length_m = ...
            1000 * ...
            total_length_km;

        total_sail_length_m = ...
            sum( ...
            Ti.SailLength_m, ...
            'omitnan');

        if total_valid_length_m > 0

            SailAreaMean_percent(i) = ...
                100 * ...
                total_sail_length_m / ...
                total_valid_length_m;

        end

        [SailAreaMin_percent(i), ...
         SailAreaMax_percent(i)] = ...
            min_max( ...
            Ti.SailArealFraction_percent);

    end

    ScanSummary = ...
        table( ...
        ScanIndex, ...
        Date, ...
        RidgeDensity_km, ...
        RidgeDensityMin_km, ...
        RidgeDensityMax_km, ...
        CharacteristicSpacing_m, ...
        CharacteristicSpacingMin_m, ...
        CharacteristicSpacingMax_m, ...
        PeakToPeakSpacingMean_m, ...
        HeightMean_m, ...
        HeightMin_m, ...
        HeightMax_m, ...
        WidthFixedMean_m, ...
        WidthFixedMin_m, ...
        WidthFixedMax_m, ...
        WidthHalfMean_m, ...
        WidthHalfMin_m, ...
        WidthHalfMax_m, ...
        RoughnessMean_m, ...
        RoughnessMin_m, ...
        RoughnessMax_m, ...
        SailAreaMean_percent, ...
        SailAreaMin_percent, ...
        SailAreaMax_percent);

end


function [mn,mx] = ...
    min_max( ...
    x)

    x = ...
        x(isfinite(x));

    if isempty(x)

        mn = NaN;

        mx = NaN;

        return

    end

    mn = ...
        min(x);

    mx = ...
        max(x);

end


function plot_directional_band( ...
    ax, ...
    time, ...
    ymean, ...
    ymin, ...
    ymax)

    hold(ax,'on');

    box(ax,'on');

    good_band = ...
        ~isnat(time) & ...
        isfinite(ymin) & ...
        isfinite(ymax);

    tb = ...
        time(good_band);

    ylo = ...
        ymin(good_band);

    yhi = ...
        ymax(good_band);

    if ~isempty(tb)

        fill( ...
            ax, ...
            [tb; flipud(tb)], ...
            [ylo; flipud(yhi)], ...
            [0.85 0.85 0.85], ...
            'EdgeColor','none', ...
            'FaceAlpha',0.6, ...
            'DisplayName','Directional range');

    end

    good_mean = ...
        ~isnat(time) & ...
        isfinite(ymean);

    plot( ...
        ax, ...
        time(good_mean), ...
        ymean(good_mean), ...
        '-o', ...
        'LineWidth',1.3, ...
        'MarkerSize',4, ...
        'DisplayName','Pooled value');

end
% =========================================================
% POOLED STANDARD DEVIATIONS FROM SUFFICIENT MOMENTS
% =========================================================
function [density_sd,width_sd,height_sd] = ...
    calculate_pooled_sd(T,Summary)

n = height(Summary);
density_sd = nan(n,1);
width_sd = nan(n,1);
height_sd = nan(n,1);
for i = 1:n
    Ti = T(T.ScanIndex == Summary.ScanIndex(i),:);
    L = sum(Ti.TransectLength_km,'omitnan');
    if L > 0 && isfinite(Summary.RidgeDensity_km(i))
        mu = Summary.RidgeDensity_km(i);
        E2 = sum(Ti.DensityCountSqOverLength,'omitnan')/L;
        % Length-weighted population SD of individual profile density.
        density_sd(i) = sqrt(max(0,E2-mu^2));
    end
    N = sum(Ti.NMorphologyRidges,'omitnan');
    if N > 1
        meanH = Summary.HeightMean_m(i);
        meanW = Summary.WidthFixedMean_m(i);
        H2 = sum(Ti.HeightSumSq_m2,'omitnan');
        W2 = sum(Ti.WidthFixedSumSq_m2,'omitnan');
        % Sample SD across all ridge crossings in six directions.
        height_sd(i) = sqrt(max(0,(H2-N*meanH^2)/(N-1)));
        width_sd(i) = sqrt(max(0,(W2-N*meanW^2)/(N-1)));
    end
end
end
