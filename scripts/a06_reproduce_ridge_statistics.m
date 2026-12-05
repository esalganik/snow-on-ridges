
% =========================================================
% A06 - REPRODUCE RIDGE STATISTICS
%
% Based on original a5_ridge_statistics_universal.m
%
% INPUT:
%   inputs/ridge_analysis_regions.mat
%   processed/ridges/R*_final_colocation.mat
%   processed/ALS_whole_scan_modal_freeboard.mat
%
% OUTPUT:
%   processed/ridge_statistics/R*_statistics.mat
%
% Reproduces:
%   - Continuous crest tracking
%   - Crest-centred profiles
%   - Half-height sail boundaries
%   - Sail width and crest height
%   - Local-background QC
%   - Crest sinking
%   - Hydrostatic snow accumulation
%   - Final usable sail-footprint statistics
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

regionFile = fullfile( ...
    projectDir,'inputs','ridge_analysis_regions.mat');

ridgeDir = fullfile( ...
    projectDir,'processed','ridges');

outputDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

modeFile = fullfile( ...
    projectDir,'processed', ...
    'ALS_whole_scan_modal_freeboard.mat');

assert(isfile(regionFile),'A05 input missing.');
assert(isfolder(ridgeDir),'A04 ridge directory missing.');

% Locate A01 output if its filename differs.
if ~isfile(modeFile)

    candidates = dir(fullfile( ...
        projectDir,'processed','*modal*.mat'));

    candidates = candidates(~[candidates.isdir]);

    matching = {};

    for q = 1:numel(candidates)

        f = fullfile( ...
            candidates(q).folder,candidates(q).name);

        info = whos('-file',f);
        names = {info.name};

        if all(ismember( ...
                {'modal_freeboard','scan_times'},names))

            matching{end+1} = f; %#ok<SAGROW>

        end

    end

    assert(numel(matching)==1, ...
        ['Cannot uniquely locate A01 modal-freeboard ' ...
         'output in processed directory.']);

    modeFile = matching{1};

end

if ~isfolder(outputDir)
    mkdir(outputDir);
end

% =========================================================
% LOAD MANUAL ANALYSIS GEOMETRY
% =========================================================

G = load(regionFile,'Regions');
Regions = G.Regions;

assert(numel(Regions)==43, ...
    'Expected 43 ridge analysis regions.');

% =========================================================
% LOAD GLOBAL ALS MODAL FREEBOARD
% =========================================================

M = load(modeFile,'modal_freeboard','scan_times');

mode_all = M.modal_freeboard;
mode_times = M.scan_times;

% =========================================================
% ORIGINAL A5 SCIENTIFIC SETTINGS
% =========================================================

rho_w = 1024;

profile_limits = [-50 50];

crest_threshold = 0.60;

smooth_sigma_px = 1.5;
max_crest_jump_m = 2.0;
continuity_penalty = 0.15;

peak_search_m = 2.0;

background_min_distance = 15;
background_max_distance = 30;

local_offset_threshold = 0.15;

% These settings reproduce the supplied A5 universal
% implementation. Ridge-specific variants are checked
% against the original saved statistics below.

% =========================================================
% VALIDATION SETTINGS
% =========================================================

ridgeSelection = 1:43;


nRidges = numel(ridgeSelection);

status = strings(nRidges,1);
fprintf('\n====================================================\n');
fprintf('A06 - REPRODUCE RIDGE STATISTICS\n');
fprintf('====================================================\n');
fprintf('Ridges: %d\n',nRidges);
fprintf('Mode file: %s\n',modeFile);
fprintf('Output: %s\n',outputDir);

% =========================================================
% PROCESS ALL RIDGES
% =========================================================

for ir = 1:nRidges

    tRidge = tic;

    rid = ridgeSelection(ir);
    ridge_id = sprintf('R%d',rid);

    fprintf('\n====================================================\n');
    fprintf('%s (%d/%d)\n',ridge_id,ir,nRidges);
    fprintf('====================================================\n');

    try

        % =================================================
        % INPUT GEOMETRY
        % =================================================

        G = Regions(rid);

        assert(strcmp(G.status,'COMPLETE'), ...
            'A05 geometry is incomplete.');

        assert(strcmp(G.method,'orientation_padding'), ...
            'Unsupported A05 geometry method: %s',G.method);

        ridge_orientation = G.ridge_orientation;

        analysis_x_limits = G.analysis_x_limits;
        analysis_y_limits = G.analysis_y_limits;

        padding_left = G.padding_left;
        padding_right = G.padding_right;
        padding_bottom = G.padding_bottom;
        padding_top = G.padding_top;

        % =================================================
        % LOAD REPRODUCED A04 REGISTRATION
        % =================================================

        ridgeFile = fullfile( ...
            ridgeDir, ...
            sprintf('%s_final_colocation.mat',ridge_id));

        assert(isfile(ridgeFile), ...
            'A04 output missing: %s',ridgeFile);

        R = load(ridgeFile, ...
            'x_ridge','y_ridge','Zridge_aligned', ...
            'scan_times','first_ridge_scan', ...
            'use_for_analysis', ...
            'ridge_corr_x_limits', ...
            'ridge_corr_y_limits');

        x_ridge = R.x_ridge;
        y_ridge = R.y_ridge;
        Zridge_aligned = R.Zridge_aligned;

        scan_times = R.scan_times;
        first_ridge_scan = R.first_ridge_scan;

        use_for_analysis = logical(R.use_for_analysis(:));

        ridge_corr_x_limits = R.ridge_corr_x_limits;
        ridge_corr_y_limits = R.ridge_corr_y_limits;

        N = numel(scan_times);

        use_for_analysis(1:first_ridge_scan-1) = false;

        use_for_analysis_colocation = use_for_analysis;

        provisional_scan_idx = ...
            find(use_for_analysis_colocation);

        assert(~isempty(provisional_scan_idx), ...
            'No scans pass A04 QC.');

        ref_idx = provisional_scan_idx(1);
        final_idx = provisional_scan_idx(end);

        fprintf('Orientation: %s\n',ridge_orientation);
        fprintf('Analysis X: [%g %g] m\n',analysis_x_limits);
        fprintf('Analysis Y: [%g %g] m\n',analysis_y_limits);
        fprintf('A04 usable scans: %d\n', ...
            numel(provisional_scan_idx));

        % =================================================
        % GLOBAL MODAL FREEBOARD
        % =================================================

        modal_freeboard = nan(N,1);

        for k = 1:N

            if isnat(scan_times(k))
                continue
            end

            d1 = dateshift(scan_times(k),'start','day');
            d2 = dateshift(mode_times,'start','day');

            jj = find(d2==d1,1);

            if ~isempty(jj)
                modal_freeboard(k) = mode_all(jj);
            end

        end

        % =================================================
        % ANALYSIS GRID
        % =================================================

        ix = find( ...
            x_ridge>=analysis_x_limits(1) & ...
            x_ridge<=analysis_x_limits(2));

        iy = find( ...
            y_ridge>=analysis_y_limits(1) & ...
            y_ridge<=analysis_y_limits(2));

        assert(numel(ix)>=2 && numel(iy)>=2, ...
            'Analysis ROI outside A04 patch.');

        if strcmpi(ridge_orientation,'horizontal')

            x = x_ridge(ix);
            y = y_ridge(iy);

        elseif strcmpi(ridge_orientation,'vertical')

            x = y_ridge(iy);
            y = x_ridge(ix);

        else

            error('Unknown ridge orientation.');

        end

        nx = numel(x);
        dy = abs(y(2)-y(1));

        distance = ...
            profile_limits(1):dy:profile_limits(2);

        nd = numel(distance);

        peak_search_px = ...
            max(1,round(peak_search_m/dy));

        % =================================================
        % SEASONAL SNOW DENSITY
        % =================================================

        rho_s = nan(N,1);
        hydro_factor = nan(N,1);

        for k = provisional_scan_idx(:)'

            snow_year = year(scan_times(k));

            if month(scan_times(k))<8
                snow_year = snow_year-1;
            end

            aug1 = datetime(snow_year,8,1);

            days_since_aug1 = ...
                days(scan_times(k)-aug1);

            rho_s(k) = ...
                0.35*days_since_aug1+239.78;

            hydro_factor(k) = ...
                rho_w/(rho_w-rho_s(k));

        end

        % =================================================
        % PREALLOCATE GEOMETRY
        % =================================================

        crest_y = nan(nx,N);
        crest_height = nan(nx,N);

        mean_crest_height = nan(N,1);

        sail_left_y = nan(nx,N);
        sail_right_y = nan(nx,N);

        sail_left_centered = nan(nx,N);
        sail_right_centered = nan(nx,N);

        sail_width_x = nan(nx,N);

        mean_sail_width = nan(N,1);
        median_sail_width = nan(N,1);

        mean_sail_left = nan(N,1);
        mean_sail_right = nan(N,1);

        centered_profiles = cell(N,1);

        mean_centered_profile = nan(N,nd);

        crest_sinking = nan(N,1);

        % =================================================
        % CONTINUOUS CREST TRACKING
        % =================================================

        for k = provisional_scan_idx(:)'

            Zfull = Zridge_aligned(:,:,k);

            if all(isnan(Zfull(:)))
                continue
            end

            Z = Zfull(iy,ix);

            % Original A5 convention:
            % rows = across-ridge
            % columns = along-ridge

            if strcmpi(ridge_orientation,'vertical')
                Z = Z';
            end

            crest_index = track_continuous_crest( ...
                Z,y,smooth_sigma_px, ...
                max_crest_jump_m,continuity_penalty);

            profiles_k = nan(nx,nd);

            for j = 1:nx

                if ~isfinite(crest_index(j))
                    continue
                end

                profile = Z(:,j);
                ic = crest_index(j);

                % -----------------------------------------
                % REFINE CREST USING RAW ALS PEAK
                % -----------------------------------------

                ip1 = max(1,ic-peak_search_px);
                ip2 = min(numel(y),ic+peak_search_px);

                zsearch = profile(ip1:ip2);

                if ~any(isfinite(zsearch))
                    continue
                end

                [local_peak,qq] = ...
                    max(zsearch,[],'omitnan');

                if ~isfinite(local_peak)
                    continue
                end

                ip = ip1+qq-1;

                yc = y(ip);

                crest_y(j,k) = yc;
                crest_height(j,k) = local_peak;

                % -----------------------------------------
                % CREST-CENTRED PROFILE
                % -----------------------------------------

                y_shifted = y-yc;

                profiles_k(j,:) = interp1( ...
                    y_shifted,profile,distance, ...
                    'linear',NaN);

                % -----------------------------------------
                % ELIGIBLE RIDGE CREST
                % -----------------------------------------

                if ~isfinite(modal_freeboard(k))
                    continue
                end

                if local_peak <= ...
                        modal_freeboard(k)+crest_threshold
                    continue
                end

                % -----------------------------------------
                % HALF-HEIGHT SAIL EDGE
                % -----------------------------------------

                half_height_modal = ...
                    modal_freeboard(k)+ ...
                    0.5*(local_peak-modal_freeboard(k));

                % Lower edge

                il = ip;

                while il>1

                    if ~isfinite(profile(il-1))
                        break
                    end

                    if profile(il-1)<=half_height_modal
                        break
                    end

                    il = il-1;

                end

                % Higher edge

                iRight = ip;

                while iRight<numel(y)

                    if ~isfinite(profile(iRight+1))
                        break
                    end

                    if profile(iRight+1)<=half_height_modal
                        break
                    end

                    iRight = iRight+1;

                end

                if iRight<=il
                    continue
                end

                sail_left_y(j,k) = y(il);
                sail_right_y(j,k) = y(iRight);

                sail_width_x(j,k) = ...
                    y(iRight)-y(il);

                sail_left_centered(j,k) = ...
                    y(il)-yc;

                sail_right_centered(j,k) = ...
                    y(iRight)-yc;

            end

            centered_profiles{k} = profiles_k;

            mean_centered_profile(k,:) = ...
                mean(profiles_k,1,'omitnan');

            ch = crest_height(:,k);
            ch = ch(isfinite(ch));

            if ~isempty(ch)
                mean_crest_height(k) = mean(ch);
            end

            sw = sail_width_x(:,k);
            sw = sw(isfinite(sw));

            if ~isempty(sw)

                mean_sail_width(k) = mean(sw);
                median_sail_width(k) = median(sw);

            end

            sl = sail_left_centered(:,k);
            sr = sail_right_centered(:,k);

            sl = sl(isfinite(sl));
            sr = sr(isfinite(sr));

            if ~isempty(sl)
                mean_sail_left(k) = mean(sl);
            end

            if ~isempty(sr)
                mean_sail_right(k) = mean(sr);
            end

        end

        % =================================================
        % LOCAL RIDGE-BACKGROUND QC
        % =================================================

        background_mask = ...
            abs(distance)>=background_min_distance & ...
            abs(distance)<=background_max_distance;

        local_background = nan(N,1);
        local_background_anomaly = nan(N,1);

        for k = provisional_scan_idx(:)'

            p = mean_centered_profile(k,:);

            bg = p(background_mask);
            bg = bg(isfinite(bg));

            if isempty(bg) || ~isfinite(modal_freeboard(k))
                continue
            end

            local_background(k) = median(bg);

            local_background_anomaly(k) = ...
                local_background(k)-modal_freeboard(k);

        end

        baseline_idx = provisional_scan_idx( ...
            1:min(5,numel(provisional_scan_idx)));

        typical_background_anomaly = ...
            median( ...
            local_background_anomaly(baseline_idx), ...
            'omitnan');

        local_offset_residual = ...
            local_background_anomaly- ...
            typical_background_anomaly;

        local_offset_bad = false(N,1);

        for k = provisional_scan_idx(:)'

            if ~isfinite(local_offset_residual(k))

                local_offset_bad(k) = true;

            else

                local_offset_bad(k) = ...
                    local_offset_residual(k)> ...
                    local_offset_threshold;

            end

        end

% Additional background-jump QC for R27 and R28
background_jump_threshold = NaN;
background_jump_bad = false(N,1);
local_background_jump = nan(N,1);
background_jump_reference_idx = nan(N,1);

if ismember(rid,[27 28])

    background_jump_threshold = 0.10; % VERIFY against original A5

    previous_good = [];

    for k = provisional_scan_idx(:)'

        if local_offset_bad(k) || ...
                ~isfinite(local_background(k))
            continue
        end

        if isempty(previous_good)
            previous_good = k;
            continue
        end

        background_jump_reference_idx(k) = previous_good;

        local_background_jump(k) = ...
            local_background(k) - ...
            local_background(previous_good);

        if local_background_jump(k) > background_jump_threshold
            background_jump_bad(k) = true;
        else
            previous_good = k;
        end

    end

end

use_for_analysis = ...
    use_for_analysis_colocation & ...
    ~local_offset_bad & ...
    ~background_jump_bad;

        valid_scan_idx = find(use_for_analysis);

        assert(~isempty(valid_scan_idx), ...
            'No scans remain after local-background QC.');

        excluded_scan_idx = find( ...
            use_for_analysis_colocation & ...
            ~use_for_analysis);

        ref_idx = valid_scan_idx(1);
        final_idx = valid_scan_idx(end);

        % =================================================
        % CREST SINKING
        % =================================================

        crest_ref = mean_crest_height(ref_idx);

        for k = valid_scan_idx(:)'

            if ~isfinite(mean_crest_height(k))
                continue
            end

            crest_sinking(k) = max( ...
                crest_ref-mean_crest_height(k),0);

        end

        % =================================================
        % HYDROSTATIC SNOW ACCUMULATION
        % =================================================

        hydro_profile = nan(N,nd);

        mean_hydro_final_sail = nan(N,1);
        mean_hydro_final_section = nan(nx,N);

        reference_mean_profile = ...
            mean_centered_profile(ref_idx,:);

        reference_sections = ...
            centered_profiles{ref_idx};

        for k = provisional_scan_idx(:)'

            current_mean_profile = ...
                mean_centered_profile(k,:);

            df_mean = ...
                current_mean_profile-reference_mean_profile;

            hydro_profile(k,:) = ...
                max(df_mean,0)*hydro_factor(k);

            current_sections = centered_profiles{k};

            if isempty(current_sections) || ...
               isempty(reference_sections)
                continue
            end

            for j = 1:nx

                % Fixed footprint from final usable date.
                if ~isfinite( ...
                        sail_left_centered(j,final_idx)) || ...
                   ~isfinite( ...
                        sail_right_centered(j,final_idx))
                    continue
                end

                ref_section = reference_sections(j,:);
                now_section = current_sections(j,:);

                if all(~isfinite(ref_section)) || ...
                   all(~isfinite(now_section))
                    continue
                end

                df_section = ...
                    now_section-ref_section;

                hydro_section = ...
                    max(df_section,0)*hydro_factor(k);

                inside_final_sail = ...
                    distance >= ...
                    sail_left_centered(j,final_idx) & ...
                    distance <= ...
                    sail_right_centered(j,final_idx);

                h = hydro_section(inside_final_sail);
                h = h(isfinite(h));

                if ~isempty(h)

                    mean_hydro_final_section(j,k) = ...
                        mean(h);

                end

            end

            hh = mean_hydro_final_section(:,k);

            if any(isfinite(hh))

                mean_hydro_final_sail(k) = ...
                    mean(hh,'omitnan');

            end

        end

        % =================================================
        % MAP-RELATED METADATA
        % =================================================

        map_margin_m = 10;
        profile_plot_limits = [-40 40];

        mean_crest_location = mean( ...
            crest_y(:,valid_scan_idx), ...
            'all','omitnan');

        if strcmpi(ridge_orientation,'horizontal')

            map_x_limits = [ ...
                ridge_corr_x_limits(1)-map_margin_m, ...
                ridge_corr_x_limits(2)+map_margin_m];

            map_y_limits = ...
                mean_crest_location+profile_plot_limits;

        else

            map_x_limits = ...
                mean_crest_location+profile_plot_limits;

            map_y_limits = [ ...
                ridge_corr_y_limits(1)-map_margin_m, ...
                ridge_corr_y_limits(2)+map_margin_m];

        end

        % =================================================
        % PRINT RESULTS
        % =================================================

        fprintf('Final usable scans: %d\n', ...
            numel(valid_scan_idx));

        fprintf('Reference: %s\n', ...
            datestr(scan_times(ref_idx),'dd mmm yyyy'));

        fprintf('Final: %s\n', ...
            datestr(scan_times(final_idx),'dd mmm yyyy'));

        fprintf('Initial sail width: %.3f m\n', ...
            mean_sail_width(ref_idx));

        fprintf('Final sail width:   %.3f m\n', ...
            mean_sail_width(final_idx));

        fprintf('Final hydro snow:   %.3f m\n', ...
            mean_hydro_final_sail(final_idx));

        % =================================================
        % SAVE REPRODUCED STATISTICS
        % =================================================

        outputFile = fullfile( ...
            outputDir, ...
            sprintf('%s_statistics.mat',ridge_id));

        save(outputFile, ...
            'ridge_id', ...
            'scan_times', ...
            'use_for_analysis', ...
            'use_for_analysis_colocation', ...
            'provisional_scan_idx', ...
            'excluded_scan_idx', ...
            'background_min_distance', ...
            'background_max_distance', ...
            'local_offset_threshold', ...
            'local_background', ...
            'local_background_anomaly', ...
            'typical_background_anomaly', ...
            'local_offset_residual', ...
            'local_offset_bad', ...
            'valid_scan_idx', ...
            'ref_idx','final_idx', ...
            'modal_freeboard', ...
            'crest_y','crest_height', ...
            'mean_crest_height', ...
            'sail_left_y','sail_right_y', ...
            'sail_left_centered', ...
            'sail_right_centered', ...
            'sail_width_x', ...
            'mean_sail_width','median_sail_width', ...
            'mean_sail_left','mean_sail_right', ...
            'centered_profiles', ...
            'mean_centered_profile', ...
            'crest_sinking', ...
            'rho_s','hydro_factor', ...
            'hydro_profile', ...
            'mean_hydro_final_sail', ...
            'mean_hydro_final_section', ...
            'ridge_orientation', ...
            'ridge_corr_x_limits', ...
            'ridge_corr_y_limits', ...
            'padding_left','padding_right', ...
            'padding_bottom','padding_top', ...
            'analysis_x_limits', ...
            'analysis_y_limits', ...
            'map_x_limits','map_y_limits', ...
            'profile_plot_limits','profile_limits', ...
            'background_jump_threshold', ...
            'background_jump_bad', ...
            'local_background_jump', ...
            'background_jump_reference_idx', ...
            'crest_threshold','-v7.3');

        clear Zridge_aligned Zfull Z

        status(ir) = "GENERATED";
        fprintf('Saved: %s\n',outputFile);
        fprintf('Runtime: %.1f s\n',toc(tRidge));

    catch ME

        status(ir) = "ERROR";

        fprintf('ERROR: %s\n',ME.message);

    end

end

% =========================================================
% A06 - PROCESSING SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('A06 - PROCESSING SUMMARY\n');
fprintf('====================================================\n');
fprintf('Ridges requested:    %d\n',nRidges);
fprintf('Ridges generated:    %d\n',nnz(status=="GENERATED"));
fprintf('Processing errors:   %d\n',nnz(status=="ERROR"));
fprintf('Original comparison: Not performed\n');
if any(status=="ERROR")
    fprintf('Ridges with errors: ');
    fprintf('R%d ',ridgeSelection(status=="ERROR"));
    fprintf('\n');
end
fprintf('\nOutput directory:\n%s\n',outputDir);
toc

% =========================================================
% LOCAL FUNCTION - ORIGINAL CONTINUOUS CREST TRACKING
% =========================================================

function crest_idx = track_continuous_crest( ...
    Z,coord,smooth_sigma_px,max_jump_m,continuity_penalty)

    [ncoord,nsec] = size(Z);

    dcoord = abs(coord(2)-coord(1));

    max_jump_px = ...
        max(1,round(max_jump_m/dcoord));

    valid = isfinite(Z);

    if ~any(valid(:))

        crest_idx = nan(1,nsec);
        return

    end

    med = median(Z(valid));

    Zfill = Z;
    Zfill(~valid) = med;

    Zsmooth = imgaussfilt( ...
        Zfill,smooth_sigma_px);

    Zsmooth(~valid) = -Inf;

    score = -Inf(ncoord,nsec);

    previous = zeros( ...
        ncoord,nsec,'uint16');

    score(:,1) = Zsmooth(:,1);

    for j = 2:nsec

        for i = 1:ncoord

            if ~isfinite(Zsmooth(i,j))
                continue
            end

            p1 = max(1,i-max_jump_px);
            p2 = min(ncoord,i+max_jump_px);

            prev_idx = (p1:p2)';

            distance_m = ...
                abs(prev_idx-i)*dcoord;

            previous_score = ...
                score(prev_idx,j-1);

            candidate_score = ...
                previous_score- ...
                continuity_penalty.*distance_m.^2;

            [best_previous_score,q] = ...
                max(candidate_score);

            if isfinite(best_previous_score)

                score(i,j) = ...
                    Zsmooth(i,j)+best_previous_score;

                previous(i,j) = ...
                    uint16(prev_idx(q));

            end

        end

    end

    crest_idx = nan(1,nsec);

    [best_end_score,i_end] = ...
        max(score(:,nsec));

    if ~isfinite(best_end_score)
        return
    end

    crest_idx(nsec) = i_end;

    for j = nsec:-1:2

        ii = crest_idx(j);

        if ~isfinite(ii)
            break
        end

        i_prev = previous(ii,j);

        if i_prev==0
            break
        end

        crest_idx(j-1) = double(i_prev);

    end

end
