
% =========================================================
% A10 - REPRODUCE ORIENTATION-CORRECTED RIDGE WIDTHS
%
% Reproduces original A40 directional sail-width correction.
%
% SCIENTIFIC INPUTS:
%   processed/ridge_snow_30m.mat
%   processed/ridge_statistics/R*_statistics.mat
%   processed/ridges/R*_final_colocation.mat
%
% OUTPUT:
%   processed/ridge_width_corrected.mat
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','ridge_snow_30m.mat');

statsDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

gridDir = fullfile( ...
    projectDir,'processed','ridges');

outputFile = fullfile( ...
    projectDir,'processed','ridge_width_corrected.mat');

assert(isfile(inputFile), ...
    'A09 output missing: %s',inputFile);

assert(isfolder(statsDir), ...
    'A06 statistics directory missing.');

assert(isfolder(gridDir), ...
    'A04 ridge-grid directory missing.');

% =========================================================
% ORIGINAL A40 SETTINGS
% =========================================================

angles_deg = 0:15:165;

profile_step_m = 0.5;
profile_half_length_m = 65;

width_limits_m = [1 60];
width_offset_m = 0.45;

along_crest_step_m = 2;

min_valid_directions = 6;
min_section_fraction = 0.50;

reproduction_abs_m = 1.0;
reproduction_frac = 0.15;

season_start = datetime(2019,10,1);

% =========================================================
% DIRECTIONAL SAMPLING GRID
% =========================================================

q = -profile_half_length_m: ...
    profile_step_m:profile_half_length_m;

ic = (numel(q)+1)/2;

ang = deg2rad(angles_deg(:));

dx = cos(ang)*q;
dy = sin(ang)*q;

% =========================================================
% LOAD REPRODUCED A09 OBSERVATIONS
% =========================================================

A = load(inputFile,'SnowObservations');

assert(isfield(A,'SnowObservations'), ...
    'SnowObservations missing from A09.');

T = A.SnowObservations;

required = { ...
    'RidgeID','ScanIndex','DateNum', ...
    'AgeDays','SeasonDay','W_A35_m', ...
    'H_A35_m','WH_A35','Snow30_cm','IceCode'};

assert(all(ismember( ...
    required,T.Properties.VariableNames)), ...
    'A09 observation table is incomplete.');

T = sortrows(T,{'RidgeID','ScanIndex'});

nObs = height(T);
ridgeIDs = unique(T.RidgeID);

assert(nObs>0,'A09 observation table is empty.');

% Keep the original A40 numeric record ordering.
records = nan(nObs,15);

records(:,1:10) = [ ...
    T.RidgeID, ...
    T.ScanIndex, ...
    T.DateNum, ...
    T.AgeDays, ...
    T.SeasonDay, ...
    T.W_A35_m, ...
    T.H_A35_m, ...
    T.WH_A35, ...
    T.Snow30_cm, ...
    T.IceCode];

% A40 initializes diagnostic counts to zero.
records(:,13:15) = 0;

fprintf('\n====================================================\n');
fprintf('A10 - ORIENTATION-CORRECTED RIDGE WIDTHS\n');
fprintf('====================================================\n');

fprintf('Ridges: %d\n',numel(ridgeIDs));
fprintf('A09 observations: %d\n',nObs);
fprintf('Directions: %d\n',numel(angles_deg));
fprintf('Crest spacing: %.1f m\n',along_crest_step_m);
fprintf('Width threshold: modal + %.2f m\n',width_offset_m);

% =========================================================
% PROCESS EACH RIDGE
% =========================================================

for r = 1:numel(ridgeIDs)

    tr = tic;

    rid = double(ridgeIDs(r));

    ridgeID = sprintf('R%d',rid);

    statsFile = fullfile( ...
        statsDir,[ridgeID '_statistics.mat']);

    gridFile = fullfile( ...
        gridDir,[ridgeID '_final_colocation.mat']);

    assert(isfile(statsFile), ...
        'Missing A06 file: %s',statsFile);

    assert(isfile(gridFile), ...
        'Missing A04 file: %s',gridFile);

    % -----------------------------------------------------
    % LOAD REPRODUCED A06 AND A04
    % -----------------------------------------------------

    S = load(statsFile, ...
        'centered_profiles', ...
        'crest_y', ...
        'ridge_orientation', ...
        'analysis_x_limits', ...
        'analysis_y_limits', ...
        'profile_limits', ...
        'modal_freeboard');

    C = load(gridFile, ...
        'x_ridge','y_ridge','Zridge_aligned');

    requiredStats = { ...
        'centered_profiles', ...
        'crest_y', ...
        'ridge_orientation', ...
        'analysis_x_limits', ...
        'analysis_y_limits', ...
        'profile_limits', ...
        'modal_freeboard'};

    assert(all(isfield(S,requiredStats)), ...
        'A06 geometry incomplete for %s.',ridgeID);

    xx = double(C.x_ridge(:));
    yy = double(C.y_ridge(:));

    assert(numel(xx)>=3 && numel(yy)>=3, ...
        'Invalid A04 grid for %s.',ridgeID);

    assert(all(diff(xx)~=0) && ...
           all(diff(yy)~=0), ...
        'Duplicate grid coordinates for %s.',ridgeID);

    % -----------------------------------------------------
    % ORIGINAL A40 ORIENTATION
    % -----------------------------------------------------

    if strcmpi(S.ridge_orientation,'horizontal')

        a = xx( ...
            xx>=S.analysis_x_limits(1) & ...
            xx<=S.analysis_x_limits(2));

        orig_angle = 90;

    elseif strcmpi(S.ridge_orientation,'vertical')

        a = yy( ...
            yy>=S.analysis_y_limits(1) & ...
            yy<=S.analysis_y_limits(2));

        orig_angle = 0;

    else

        error('Unknown orientation for %s.',ridgeID);

    end

    a = a(:);

    assert(numel(a)==size(S.crest_y,1), ...
        'Crest/grid coordinate mismatch for %s.',ridgeID);

    assert(numel(a)>=2, ...
        'Insufficient crest coordinates for %s.',ridgeID);

    ds = median(abs(diff(a)),'omitnan');

    assert(isfinite(ds) && ds>0, ...
        'Invalid along-crest spacing for %s.',ridgeID);

    stride = max( ...
        1,round(along_crest_step_m/ds));

    sample_idx = (1:stride:numel(a))';

    [~,orig_index] = ...
        min(abs(angles_deg-orig_angle));

    % -----------------------------------------------------
    % RIDGE OBSERVATION INDICES
    % -----------------------------------------------------

    rowIdx = find(records(:,1)==rid);

    nCorrected = 0;

    for rr = rowIdx(:)'

        k = records(rr,2);

        % Original A35 values have already been
        % independently reproduced and validated by A09.

        assert(k>=1 && ...
               k<=numel(S.centered_profiles) && ...
               k<=size(S.crest_y,2) && ...
               k<=size(C.Zridge_aligned,3), ...
               'Scan index outside available arrays.');

        P = double(S.centered_profiles{k});

        if isempty(P)
            continue
        end

        if size(P,1)~=numel(a)
            continue
        end

        % -------------------------------------------------
        % ORIGINAL A40 SAIL WIDTH THRESHOLD
        % -------------------------------------------------

        xprof = linspace( ...
            S.profile_limits(1), ...
            S.profile_limits(2), ...
            size(P,2));

        [~,ipc] = min(abs(xprof));

        level = ...
            double(S.modal_freeboard(k)) + ...
            width_offset_m;

        % -------------------------------------------------
        % CREST POSITIONS
        % -------------------------------------------------

        crest_across = double(S.crest_y(:,k));

        if orig_angle==90

            cx = a;
            cy = crest_across(:);

        else

            cx = crest_across(:);
            cy = a;

        end

        kk = sample_idx;

        kk = kk( ...
            isfinite(cx(kk)) & ...
            isfinite(cy(kk)));

        if isempty(kk)
            continue
        end

        % -------------------------------------------------
        % ORIGINAL-AXIS WIDTH FOR SAMPLED SECTIONS
        % -------------------------------------------------

        w0 = nan(numel(kk),1);

        for j = 1:numel(kk)

            w0(j) = crest_width_A40( ...
                P(kk(j),:), ...
                xprof,ipc, ...
                level,width_limits_m);

        end

        original_ok = isfinite(w0);

        n_orig = nnz(original_ok);

        n_qc = 0;
        n_reprod = 0;

        W_axis_same = NaN;
        W_min = NaN;

        if n_orig>=3

            % ---------------------------------------------
            % REPRODUCE ORIGINAL A40 GRID ORIENTATION
            % ---------------------------------------------

            Z = double(C.Zridge_aligned(:,:,k));

            gx = xx;
            gy = yy;

            if gx(1)>gx(end)

                gx = flipud(gx);
                Z = fliplr(Z);

            end

            if gy(1)>gy(end)

                gy = flipud(gy);
                Z = flipud(Z);

            end

            if isequal( ...
                    size(Z), ...
                    [numel(gy),numel(gx)])

                F = griddedInterpolant( ...
                    {gy,gx},Z,'linear','none');

                wmin = nan(numel(kk),1);

                % -----------------------------------------
                % MULTIDIRECTIONAL WIDTH CALCULATION
                % -----------------------------------------

                for j = find(original_ok(:))'

                    ii = kk(j);

                    zz = F( ...
                        cy(ii)+dy, ...
                        cx(ii)+dx);

                    wd = nan(1,numel(angles_deg));

                    for d = 1:numel(angles_deg)

                        wd(d) = crest_width_A40( ...
                            zz(d,:), ...
                            q,ic,level,width_limits_m);

                    end

                    % -------------------------------------
                    % VERIFY ORIGINAL DIRECTION
                    % -------------------------------------

                    wa = wd(orig_index);

                    match = isfinite(wa) && ...
                        abs(wa-w0(j)) <= ...
                        max( ...
                        reproduction_abs_m, ...
                        reproduction_frac*w0(j));

                    if match
                        n_reprod = n_reprod+1;
                    end

                    % -------------------------------------
                    % DIRECTIONAL QC
                    % -------------------------------------

                    if ~match || ...
                       nnz(isfinite(wd)) < ...
                       min_valid_directions

                        continue

                    end

                    % Include original-axis width.
                    wmin(j) = min( ...
                        w0(j), ...
                        min(wd(isfinite(wd))));

                end

                clear F

                % -----------------------------------------
                % VALID SECTIONS
                % -----------------------------------------

                good = ...
                    isfinite(wmin) & ...
                    original_ok;

                n_qc = nnz(good);

                if n_qc>=3 && ...
                   n_qc>=min_section_fraction*n_orig

                    W_axis_same = mean(w0(good));

                    W_min = mean(wmin(good));

                    assert( ...
                        W_min<=W_axis_same+1e-8, ...
                        ['Corrected width exceeds ' ...
                         'same-section original width.']);

                end

            end

        end

        % -------------------------------------------------
        % SAVE OBSERVATION RESULTS
        % -------------------------------------------------

        records(rr,11) = W_axis_same;
        records(rr,12) = W_min;

        records(rr,13) = n_orig;
        records(rr,14) = n_qc;
        records(rr,15) = n_reprod;

        if isfinite(W_min) && W_min>0
            nCorrected = nCorrected+1;
        end

    end

    fprintf( ...
        'R%-3d  observations=%2d  corrected=%2d  %.1f s\n', ...
        rid,numel(rowIdx),nCorrected,toc(tr));

    clear C S Z

end

% =========================================================
% BUILD ORIGINAL A40 OUTPUT TABLE
% =========================================================

CorrectedObservations = array2table( ...
    records, ...
    'VariableNames',{ ...
    'RidgeID', ...
    'ScanIndex', ...
    'DateNum', ...
    'AgeDays', ...
    'SeasonDay', ...
    'W_A35_m', ...
    'H_A35_m', ...
    'WH_A35', ...
    'Snow30_cm', ...
    'IceCode', ...
    'W_axis_same_m', ...
    'W_min_m', ...
    'N_original_sections', ...
    'N_QC_sections', ...
    'N_axis_reproduced'});

CorrectedObservations.WH_axis_same = ...
    CorrectedObservations.W_axis_same_m ./ ...
    CorrectedObservations.H_A35_m;

CorrectedObservations.WH_min = ...
    CorrectedObservations.W_min_m ./ ...
    CorrectedObservations.H_A35_m;

CorrectedObservations.WidthReduction_pct = ...
    100*( ...
    1-CorrectedObservations.W_min_m ./ ...
    CorrectedObservations.W_axis_same_m);

CorrectedObservations.Date = datetime( ...
    CorrectedObservations.DateNum, ...
    'ConvertFrom','datenum');

CorrectedObservations.IceType = ...
    repmat("FYI",height(CorrectedObservations),1);

CorrectedObservations.IceType( ...
    CorrectedObservations.IceCode==2) = "SYI";

CorrectedObservations.QCpass = ...
    isfinite(CorrectedObservations.W_min_m) & ...
    CorrectedObservations.W_min_m>0;

CorrectedObservations = sortrows( ...
    CorrectedObservations, ...
    {'RidgeID','ScanIndex'});

% =========================================================
% SETTINGS
% =========================================================

Settings = struct( ...
    'angles_deg',angles_deg, ...
    'profile_step_m',profile_step_m, ...
    'profile_half_length_m',profile_half_length_m, ...
    'width_limits_m',width_limits_m, ...
    'width_offset_m',width_offset_m, ...
    'along_crest_step_m',along_crest_step_m, ...
    'min_valid_directions',min_valid_directions, ...
    'min_section_fraction',min_section_fraction, ...
    'reproduction_abs_m',reproduction_abs_m, ...
    'reproduction_frac',reproduction_frac, ...
    'season_start',season_start, ...
    'source_figure_script','Fig3_40_ridges.m', ...
    'source_correction_script', ...
    'check_40_ridges_minimum_width.m');

% =========================================================
% DIAGNOSTICS
% =========================================================

Diagnostics = struct();

Diagnostics.Nridges = numel(unique( ...
    CorrectedObservations.RidgeID));

Diagnostics.Nobservations = ...
    height(CorrectedObservations);

Diagnostics.NQC = ...
    nnz(CorrectedObservations.QCpass);

Diagnostics.Nfailed = ...
    nnz(~CorrectedObservations.QCpass);

Diagnostics.RidgesMissingCorrection = unique( ...
    CorrectedObservations.RidgeID( ...
    ~CorrectedObservations.QCpass));

% =========================================================
% INDEPENDENT PROCESSING METADATA
% =========================================================

Diagnostics.OriginalComparisonPerformed = false;

% =========================================================
% SAVE
% =========================================================

outputDir = fileparts(outputFile);

if ~isfolder(outputDir)
    mkdir(outputDir);
end

save(outputFile, ...
    'CorrectedObservations', ...
    'Settings', ...
    'Diagnostics');

% =========================================================
% FINAL REPORT
% =========================================================

fprintf('\n====================================================\n');
fprintf('A10 - FINAL SUMMARY\n');
fprintf('====================================================\n');

fprintf('Ridges:              %d\n', ...
    Diagnostics.Nridges);

fprintf('A35 observations:    %d\n', ...
    Diagnostics.Nobservations);

fprintf('Corrected QC pass:   %d\n', ...
    Diagnostics.NQC);

fprintf('Corrected QC fail:   %d\n', ...
    Diagnostics.Nfailed);

fprintf('Original comparison: Not performed\n');

fprintf('\nSaved:\n%s\n',outputFile);

fprintf('\nOriginal project unchanged.\n');
fprintf('No figures generated.\n');

toc

% =========================================================
% LOCAL FUNCTION - ORIGINAL A40 CREST-CONNECTED WIDTH
% =========================================================

function w = crest_width_A40(z,q,ic,level,limits)

    w = NaN;

    if ~isfinite(z(ic)) || z(ic)<=level
        return
    end

    il = ic;

    while il>1 && ...
          isfinite(z(il-1)) && ...
          z(il-1)>level

        il = il-1;

    end

    if il<=1 || ...
       ~isfinite(z(il-1)) || ...
       z(il-1)>level

        return
    end

    ir = ic;

    while ir<numel(z) && ...
          isfinite(z(ir+1)) && ...
          z(ir+1)>level

        ir = ir+1;

    end

    if ir>=numel(z) || ...
       ~isfinite(z(ir+1)) || ...
       z(ir+1)>level

        return
    end

    dl = z(il)-z(il-1);

    dr = z(ir+1)-z(ir);

    if dl<=0 || dr>=0
        return
    end

    xl = q(il-1) + ...
        (level-z(il-1))* ...
        (q(il)-q(il-1))/dl;

    xr = q(ir) + ...
        (level-z(ir))* ...
        (q(ir+1)-q(ir))/dr;

    v = xr-xl;

    if isfinite(v) && ...
       v>=limits(1) && ...
       v<=limits(2)

        w = v;

    end

end
