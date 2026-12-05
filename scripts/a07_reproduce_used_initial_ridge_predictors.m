
% =========================================================
% A07 - REPRODUCE USED INITIAL RIDGE PREDICTORS
%
% Reproduces the four original A6 fields used by the
% supplementary initial-morphology analysis.
%
% INPUT:
% processed/ridge_statistics/R*_statistics.mat
%
% OUTPUT:
% Appends compact ridge_predictors to reproduced A06 MAT.
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

statsDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

assert(isfolder(statsDir), ...
    'A06 statistics directory is missing.');

% =========================================================
% SETTINGS
% =========================================================

ridgeSelection = 1:43;

roughness_smoothing_m = 5;

nRidges = numel(ridgeSelection);

status = strings(nRidges,1);

% Only fields actually required by downstream analysis.
predictorFields = { ...
    'initial_sail_height', ...
    'initial_sail_width_fwhm', ...
    'initial_smallscale_p95p05', ...
    'maximum_snow_accumulation'};

fprintf('\n============================================\n');
fprintf('A07 - INITIAL MORPHOLOGY PREDICTORS\n');
fprintf('============================================\n');
fprintf('Ridges: %d\n',nRidges);
fprintf('Across-ridge smoothing: %.1f m\n', ...
    roughness_smoothing_m);

% =========================================================
% PROCESS RIDGES
% =========================================================

for ir = 1:nRidges

    rid = ridgeSelection(ir);
    ridge_id = sprintf('R%d',rid);

    fprintf('\n============================================\n');
    fprintf('%s (%d/%d)\n',ridge_id,ir,nRidges);
    fprintf('============================================\n');

    try

        % ---------------------------------------------
        % LOAD REPRODUCED A06 OUTPUT
        % ---------------------------------------------

        statsFile = fullfile( ...
            statsDir,[ridge_id '_statistics.mat']);

        assert(isfile(statsFile), ...
            'Missing A06 statistics: %s',statsFile);

        S = load(statsFile);

        required = { ...
            'ref_idx', ...
            'final_idx', ...
            'valid_scan_idx', ...
            'modal_freeboard', ...
            'local_background', ...
            'crest_height', ...
            'mean_sail_width', ...
            'centered_profiles', ...
            'sail_left_centered', ...
            'sail_right_centered', ...
            'profile_limits', ...
            'mean_hydro_final_sail'};

        assert(all(isfield(S,required)), ...
            'Required A06 variables missing.');

        ref_idx = S.ref_idx;
        valid_idx = S.valid_scan_idx(:);

        % ---------------------------------------------
        % INITIAL REFERENCE FREEBOARD
        %
        % Original A6:
        % local background, fallback to global mode.
        % ---------------------------------------------

        reference_freeboard = ...
            S.local_background(ref_idx);

        if ~isfinite(reference_freeboard)

            reference_freeboard = ...
                S.modal_freeboard(ref_idx);

        end

        assert(isfinite(reference_freeboard), ...
            'No finite initial reference freeboard.');

        % ---------------------------------------------
        % 1. INITIAL SAIL HEIGHT
        % ---------------------------------------------

        crest_above_background = ...
            S.crest_height(:,ref_idx) - ...
            reference_freeboard;

        crest_values = ...
            crest_above_background( ...
            isfinite(crest_above_background));

        if isempty(crest_values)

            initial_sail_height = NaN;

        else

            initial_sail_height = ...
                mean(crest_values,'omitnan');

        end

        % ---------------------------------------------
        % 2. INITIAL FWHM SAIL WIDTH
        %
        % Original A6 uses the A5 mean sail width.
        % ---------------------------------------------

        initial_sail_width_fwhm = ...
            S.mean_sail_width(ref_idx);

        % ---------------------------------------------
        % 3. INITIAL SMALL-SCALE ROUGHNESS
        %
        % Original A6:
        % - use initial A5 sail footprint
        % - fill missing values
        % - smooth cross-ridge profile over 5 m
        % - collect residuals from all sections
        % - calculate pooled P95-P05
        % ---------------------------------------------

        profiles = S.centered_profiles{ref_idx};

        assert(~isempty(profiles), ...
            'Initial centered profiles are empty.');

        [nSections,nPoints] = size(profiles);

        distance = linspace( ...
            S.profile_limits(1), ...
            S.profile_limits(2), ...
            nPoints);

        profile_resolution = ...
            abs(distance(2)-distance(1));

        smoothing_px = max(3,round( ...
            roughness_smoothing_m/profile_resolution));

        residuals_all = [];

        for j = 1:nSections

            left_edge = ...
                S.sail_left_centered(j,ref_idx);

            right_edge = ...
                S.sail_right_centered(j,ref_idx);

            if ~isfinite(left_edge) || ...
               ~isfinite(right_edge)

                continue

            end

            inside = ...
                distance >= left_edge & ...
                distance <= right_edge;

            z = profiles(j,inside);

            if sum(isfinite(z)) < 5
                continue
            end

            z_fill = fillmissing( ...
                z,'linear','EndValues','nearest');

            if numel(z_fill) < 3
                continue
            end

            window_here = min( ...
                smoothing_px,numel(z_fill));

            window_here = max(window_here,3);

            z_smooth = smoothdata( ...
                z_fill,'movmean',window_here);

            residual = z_fill-z_smooth;

            residual = ...
                residual(isfinite(residual));

            if isempty(residual)
                continue
            end

            residuals_all = [ ...
                residuals_all; residual(:)]; %#ok<AGROW>

        end

        if isempty(residuals_all)

            initial_smallscale_p95p05 = NaN;

        else

            initial_smallscale_p95p05 = ...
                prctile(residuals_all,95) - ...
                prctile(residuals_all,5);

        end

        % ---------------------------------------------
        % 4. MAXIMUM SNOW ACCUMULATION
        %
        % Original A6: maximum of A5 fixed-final-sail
        % snow accumulation over valid scans.
        % ---------------------------------------------

        maximum_snow_accumulation = max( ...
            S.mean_hydro_final_sail(valid_idx), ...
            [],'omitnan');

        % ---------------------------------------------
        % COMPACT DOWNSTREAM STRUCTURE
        % ---------------------------------------------

        ridge_predictors = struct;

        ridge_predictors.initial_sail_height = ...
            initial_sail_height;

        ridge_predictors.initial_sail_width_fwhm = ...
            initial_sail_width_fwhm;

        ridge_predictors.initial_smallscale_p95p05 = ...
            initial_smallscale_p95p05;

        ridge_predictors.maximum_snow_accumulation = ...
            maximum_snow_accumulation;

        % ---------------------------------------------
        % SAVE ONLY USED PREDICTORS
        %
        % Preserve every existing A06 variable.
        % Never modify the original project.
        % ---------------------------------------------

        save(statsFile,'ridge_predictors','-append');
        status(ir) = "GENERATED";

        % ---------------------------------------------
        % PRINT SUMMARY
        % ---------------------------------------------

        fprintf('Initial height:    %.4f m\n', ...
            initial_sail_height);

        fprintf('Initial FWHM:      %.4f m\n', ...
            initial_sail_width_fwhm);

        fprintf('Initial roughness: %.4f m\n', ...
            initial_smallscale_p95p05);

        fprintf('Maximum snow:      %.4f m\n', ...
            maximum_snow_accumulation);

        fprintf('Predictors saved: %s\n',statsFile);

    catch ME

        status(ir) = "ERROR";

        fprintf('ERROR: %s\n',ME.message);

    end

end

% =========================================================
% A07 - PROCESSING SUMMARY
% =========================================================

fprintf('\n============================================\n');
fprintf('A07 - PROCESSING SUMMARY\n');
fprintf('============================================\n');
fprintf('Ridges requested:    %d\n',nRidges);
fprintf('Predictor files updated: %d\n',nnz(status=="GENERATED"));
fprintf('Processing errors:   %d\n',nnz(status=="ERROR"));
fprintf('Original comparison: Not performed\n');
if any(status=="ERROR")
    fprintf('Ridges with errors: ');
    fprintf('R%d ',ridgeSelection(status=="ERROR"));
    fprintf('\n');
end
fprintf('\nOutput directory:\n%s\n',statsDir);
toc
