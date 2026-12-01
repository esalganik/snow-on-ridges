% d01: Local Allie's Ridge colocation from 15 pre-colocated ALS surveys
% Adapted from a4_auto_colocation_fixed.m (original method and QC).
% All 15 ALS scans use the same anchor (-130, -650) m, beginning at scan 5.
% Original global ALS colocated MAT files are READ ONLY.
% All generated files are saved under diagnostic_magnaprobe only.
tic

% =========================================================
% User settings and project paths
% =========================================================

ridge_id = 'MP01';                % Identifier for this diagnostic ridge
anchor_x = -130;                 % m in global colocated ALS coordinates
anchor_y = -650;                 % m in global colocated ALS coordinates
first_ridge_scan = 5;            % 1-based index in date-sorted ALS files

script_dir = fileparts(mfilename('fullpath'));
project_root = fileparts(script_dir);
pipeline_dir = fullfile(project_root,'processed','allies_validation');
data_dir = fullfile(project_root,'processed','ALS_large_colocated');
local_processed_dir = pipeline_dir;
figure_dir = fullfile(project_root,'figures');

if ~isfolder(data_dir)
    error('Input ALS folder not found: %s',data_dir);
end
if ~isfolder(local_processed_dir), mkdir(local_processed_dir); end
if ~isfolder(figure_dir), mkdir(figure_dir); end

files = dir(fullfile(data_dir,'ALS_colocated_*.mat'));
[~,order] = sort({files.name});
files = files(order);
N = numel(files);

if N ~= 15
    error('Expected 15 ALS scans, found %d in %s',N,data_dir);
end
if first_ridge_scan < 1 || first_ridge_scan > N
    error('first_ridge_scan must be between 1 and %d.',N);
end

scan_times = NaT(N,1);
for k = 1:N
    M = matfile(fullfile(files(k).folder,files(k).name));
    scan_times(k) = M.scan_time;
end

% Same physical anchor in every scan, without manual re-selection.
% Earlier scans are deliberately excluded from registration.
ridge_anchor_points = nan(N,2);
ridge_anchor_points(first_ridge_scan:N,1) = anchor_x;
ridge_anchor_points(first_ridge_scan:N,2) = anchor_y;

output_file = fullfile(local_processed_dir, ...
    sprintf('%s_final_colocation.mat',ridge_id));
if isfile(output_file)
    fprintf('Using existing Allie''s Ridge ALS colocation.\n');
    return;
end

fprintf('Fixed anchor: x=%.1f m, y=%.1f m\n',anchor_x,anchor_y);
fprintf('First ridge scan: %d (%s)\n',first_ridge_scan, ...
    datestr(scan_times(first_ridge_scan),'yyyy-mm-dd'));

% =========================================================
% Ridge settings
% ==========================================================

ref_idx = first_ridge_scan;

% Correlation ROI relative to the fixed anchor
ridge_corr_x_limits = [-60 50];
ridge_corr_y_limits = [-60 60];

% Larger working patch around anchor
work_radius_x_m = 200;
work_radius_y_m = 120;

% Rotation search
coarse_angles = -15:0.25:15;

fine_angle_range = 0.50;
fine_angle_step = 0.05;

% Maximum residual translation
max_shift_m = 50;

% Analysis-quality thresholds
min_valid_fraction = 0.90;
min_corr_for_analysis = 0.50;

% ---------------------------------------------------------
% Reference mode
%
% 'initial'
%     Every scan is correlated with the initial ridge scan.
%
% 'previous_good'
%     Every scan is correlated with the most recent earlier
%     scan that passed BOTH coverage and correlation QC.
%
% A bad scan never becomes the reference for the next scan.
% ---------------------------------------------------------

reference_mode = 'previous_good';

if ~ismember(reference_mode,{'initial','previous_good'})
    error( ...
        'reference_mode must be ''initial'' or ''previous_good''.');
end


% =========================================================
% Output arrays
% ==========================================================

ridge_rot = nan(N,1);

% Stored as [dx dy] in pixels
ridge_shift = nan(N,2);

ridge_corr = nan(N,1);

% Reference actually used for each scan
ridge_reference_idx = nan(N,1);

% Preliminary coverage measured immediately after registration.
% Used to decide whether a scan can become the next reference.
registration_valid_fraction = nan(N,1);
registration_good = false(N,1);


% =========================================================
% Reference grid
% ==========================================================

ref_path = fullfile( ...
    data_dir, ...
    files(ref_idx).name);

Mref = matfile(ref_path);

x_ref = Mref.x_common;
y_ref = Mref.y_common;

dx = abs(x_ref(2)-x_ref(1));
dy = abs(y_ref(2)-y_ref(1));


% =========================================================
% Convert physical sizes to pixels
% ==========================================================

work_radius_x = ...
    round(work_radius_x_m/dx);

work_radius_y = ...
    round(work_radius_y_m/dy);

max_shift_x_px = ...
    round(max_shift_m/dx);

max_shift_y_px = ...
    round(max_shift_m/dy);


% =========================================================
% Anchor-centred output coordinates
% ==========================================================

x_ridge = ...
    (-work_radius_x:work_radius_x)*dx;

y_ridge = ...
    (-work_radius_y:work_radius_y)*dy;


% =========================================================
% Correlation ROI indices
% ==========================================================

ix_corr = find( ...
    x_ridge >= ridge_corr_x_limits(1) & ...
    x_ridge <= ridge_corr_x_limits(2));

iy_corr = find( ...
    y_ridge >= ridge_corr_y_limits(1) & ...
    y_ridge <= ridge_corr_y_limits(2));

if isempty(ix_corr) || isempty(iy_corr)
    error( ...
        'Correlation ROI does not fall inside working patch.');
end


% =========================================================
% Print settings
% ==========================================================

fprintf('\n%s LOCAL RIDGE COLOCATION\n',ridge_id);
fprintf('=============================\n');

fprintf( ...
    '\nInitial reference scan: %d (%s)\n', ...
    ref_idx, ...
    datestr(scan_times(ref_idx),'yyyy-mm-dd'));

fprintf( ...
    'Reference mode: %s\n', ...
    reference_mode);

fprintf( ...
    'Grid spacing: %.2f x %.2f m\n', ...
    dx,dy);

fprintf( ...
    'Working patch: %.0f x %.0f m\n', ...
    2*work_radius_x_m, ...
    2*work_radius_y_m);

fprintf( ...
    'Correlation ROI: %.0f x %.0f m\n', ...
    diff(ridge_corr_x_limits), ...
    diff(ridge_corr_y_limits));

fprintf( ...
    'Correlation ROI relative to anchor:\n');

fprintf( ...
    '    x = %.0f to %.0f m\n', ...
    ridge_corr_x_limits(1), ...
    ridge_corr_x_limits(2));

fprintf( ...
    '    y = %.0f to %.0f m\n', ...
    ridge_corr_y_limits(1), ...
    ridge_corr_y_limits(2));

fprintf( ...
    'Maximum residual shift: +/- %.0f m\n', ...
    max_shift_m);

fprintf( ...
    'Minimum valid coverage: %.0f%%\n', ...
    100*min_valid_fraction);

fprintf( ...
    'Minimum correlation: %.2f\n', ...
    min_corr_for_analysis);


% =========================================================
% Load anchor-centred working patches
% ==========================================================

fprintf( ...
    '\nLoading %s working patches...\n\n', ...
    ridge_id);

Zwork = cell(N,1);
valid_work = cell(N,1);

for k = first_ridge_scan:N

    if ~all(isfinite(ridge_anchor_points(k,:)))

        fprintf( ...
            '%s: no anchor, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    file_path = ...
        fullfile(data_dir,files(k).name);

    M = matfile(file_path);

    x = M.x_common;
    y = M.y_common;

    x_anchor = ...
        ridge_anchor_points(k,1);

    y_anchor = ...
        ridge_anchor_points(k,2);

    % Nearest ALS grid point to manual anchor
    [~,ix_anchor] = ...
        min(abs(x-x_anchor));

    [~,iy_anchor] = ...
        min(abs(y-y_anchor));

    % Working patch boundaries
    ix1 = ix_anchor-work_radius_x;
    ix2 = ix_anchor+work_radius_x;

    iy1 = iy_anchor-work_radius_y;
    iy2 = iy_anchor+work_radius_y;

    if ix1 < 1 || ...
       ix2 > numel(x) || ...
       iy1 < 1 || ...
       iy2 > numel(y)

        fprintf( ...
            '%s: working patch outside ALS map, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    % Load local working patch
    Z = M.Zaligned( ...
        iy1:iy2, ...
        ix1:ix2);

    % Skip completely empty patches
    if ~any(isfinite(Z(:)))

        fprintf( ...
            '%s: working patch is all NaN, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    Zwork{k} = Z;

    valid_work{k} = ...
        isfinite(Z);

    fprintf( ...
        '%s: anchor x = %8.2f, y = %8.2f\n', ...
        datestr(scan_times(k),'yyyy-mm-dd'), ...
        x_anchor, ...
        y_anchor);
end


% =========================================================
% Initial reference patch
% ==========================================================

if isempty(Zwork{ref_idx}) || ...
        ~any(isfinite(Zwork{ref_idx}(:)))

    error( ...
        'Initial reference scan %d has no valid %s patch.', ...
        ref_idx, ...
        ridge_id);
end

ridge_rot(ref_idx) = 0;
ridge_shift(ref_idx,:) = [0 0];
ridge_corr(ref_idx) = 1;
ridge_reference_idx(ref_idx) = ref_idx;

% Storage of scans after transformation into the common grid
Zaligned_temp = cell(N,1);
valid_aligned_temp = cell(N,1);

Zaligned_temp{ref_idx} = ...
    Zwork{ref_idx};

valid_aligned_temp{ref_idx} = ...
    valid_work{ref_idx};

% Initial-reference coverage inside correlation ROI
valid_ref_roi = ...
    valid_work{ref_idx}(iy_corr,ix_corr);

registration_valid_fraction(ref_idx) = ...
    sum(valid_ref_roi(:))/numel(valid_ref_roi);

registration_good(ref_idx) = ...
    registration_valid_fraction(ref_idx) >= ...
    min_valid_fraction;

if ~registration_good(ref_idx)

    error( ...
        ['Initial reference scan has only %.1f%% valid ' ...
         'coverage inside correlation ROI.'], ...
        100*registration_valid_fraction(ref_idx));
end

% Most recent good reference
last_good_idx = ref_idx;


% =========================================================
% Local alignment
% ==========================================================

fprintf( ...
    '\n%s local alignment:\n\n', ...
    ridge_id);

for k = first_ridge_scan:N

    if k == ref_idx

        fprintf( ...
            '%s: initial reference scan\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    if isempty(Zwork{k}) || ...
            ~any(isfinite(Zwork{k}(:)))

        fprintf( ...
            '%s: no finite data, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end


    % -----------------------------------------------------
    % Choose reference
    % -----------------------------------------------------

    if strcmp(reference_mode,'initial')

        current_ref_idx = ref_idx;

    else

        current_ref_idx = last_good_idx;

    end

    ridge_reference_idx(k) = ...
        current_ref_idx;


    % -----------------------------------------------------
    % Reference is already transformed into common grid
    % -----------------------------------------------------

    Zref_current = ...
        Zaligned_temp{current_ref_idx};

    if isempty(Zref_current) || ...
            ~any(isfinite(Zref_current(:)))

        fprintf( ...
            '%s: selected reference is invalid, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    Zref_temp = ...
        replace_nans_with_median(Zref_current);

    Zref_corr = ...
        Zref_temp(iy_corr,ix_corr);

    if ~any(isfinite(Zref_corr(:)))

        fprintf( ...
            '%s: reference correlation ROI invalid, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end


    % -----------------------------------------------------
    % Moving scan
    % -----------------------------------------------------

    Zmoving_full = ...
        replace_nans_with_median(Zwork{k});

    best_c = -Inf;
    best_a = NaN;
    best_s = [NaN NaN];


    % -----------------------------------------------------
    % Coarse rotation search
    % -----------------------------------------------------

    for ang = coarse_angles

        Zrot_full = imrotate( ...
            Zmoving_full, ...
            ang, ...
            'bicubic', ...
            'crop');

        Zmoving_corr = ...
            Zrot_full(iy_corr,ix_corr);

        if ~any(isfinite(Zmoving_corr(:)))
            continue
        end

        Zmoving_corr = ...
            replace_nans_with_median( ...
            Zmoving_corr);

        Ccorr = normxcorr2( ...
            Zmoving_corr, ...
            Zref_corr);

        [cmax,shift] = ...
            best_limited_correlation_xy( ...
            Ccorr, ...
            size(Zmoving_corr), ...
            max_shift_x_px, ...
            max_shift_y_px);

        if isfinite(cmax) && cmax > best_c

            best_c = cmax;
            best_a = ang;
            best_s = shift;

        end
    end


    % -----------------------------------------------------
    % No valid coarse result
    % -----------------------------------------------------

    if ~isfinite(best_c) || ...
            ~isfinite(best_a)

        fprintf( ...
            '%s: no valid correlation found, skipped\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end


    % -----------------------------------------------------
    % Fine rotation search
    % -----------------------------------------------------

    fine_angles = ...
        best_a-fine_angle_range : ...
        fine_angle_step : ...
        best_a+fine_angle_range;

    for ang = fine_angles

        Zrot_full = imrotate( ...
            Zmoving_full, ...
            ang, ...
            'bicubic', ...
            'crop');

        Zmoving_corr = ...
            Zrot_full(iy_corr,ix_corr);

        if ~any(isfinite(Zmoving_corr(:)))
            continue
        end

        Zmoving_corr = ...
            replace_nans_with_median( ...
            Zmoving_corr);

        Ccorr = normxcorr2( ...
            Zmoving_corr, ...
            Zref_corr);

        [cmax,shift] = ...
            best_limited_correlation_xy( ...
            Ccorr, ...
            size(Zmoving_corr), ...
            max_shift_x_px, ...
            max_shift_y_px);

        if isfinite(cmax) && cmax > best_c

            best_c = cmax;
            best_a = ang;
            best_s = shift;

        end
    end


    % -----------------------------------------------------
    % Store transformation
    % -----------------------------------------------------

    ridge_rot(k) = ...
        best_a;

    ridge_shift(k,:) = ...
        best_s;

    ridge_corr(k) = ...
        best_c;


    % -----------------------------------------------------
    % Transform current scan into common grid NOW
    %
    % This transformed result can then become the reference
    % for a later scan.
    % -----------------------------------------------------

    Ztemp = ...
        replace_nans_with_median(Zwork{k});

    valid = ...
        valid_work{k};

    Zrot = imrotate( ...
        Ztemp, ...
        ridge_rot(k), ...
        'bicubic', ...
        'crop');

    valid_rot = imrotate( ...
        double(valid), ...
        ridge_rot(k), ...
        'nearest', ...
        'crop');

    valid_rot = ...
        valid_rot > 0.5;

    Zfinal = imtranslate( ...
        Zrot, ...
        ridge_shift(k,:), ...
        'FillValues',NaN);

    valid_final = imtranslate( ...
        double(valid_rot), ...
        ridge_shift(k,:), ...
        'FillValues',0);

    valid_final = ...
        valid_final > 0.5;

    Zfinal(~valid_final) = ...
        NaN;

    Zaligned_temp{k} = ...
        Zfinal;

    valid_aligned_temp{k} = ...
        valid_final;


    % -----------------------------------------------------
    % Coverage of newly aligned scan
    % -----------------------------------------------------

    valid_roi = ...
        valid_final(iy_corr,ix_corr);

    registration_valid_fraction(k) = ...
        sum(valid_roi(:))/numel(valid_roi);


    % -----------------------------------------------------
    % Can this scan become reference for the next one?
    % -----------------------------------------------------

    registration_good(k) = ...
        registration_valid_fraction(k) >= ...
        min_valid_fraction && ...
        ridge_corr(k) >= ...
        min_corr_for_analysis;

    if strcmp(reference_mode,'previous_good') && ...
            registration_good(k)

        last_good_idx = k;

    end


    % -----------------------------------------------------
    % Print result
    % -----------------------------------------------------

    if registration_good(k)
        good_text = 'GOOD';
    else
        good_text = 'BAD ';
    end

    fprintf( ...
        ['%s: ref=%s  rot=%+6.2f deg   ' ...
         'shift=[%+6.1f %+6.1f] m   ' ...
         'corr=%.3f   valid=%.0f%%   %s\n'], ...
        datestr(scan_times(k),'yyyy-mm-dd'), ...
        datestr(scan_times(current_ref_idx),'mmm dd'), ...
        ridge_rot(k), ...
        ridge_shift(k,1)*dx, ...
        ridge_shift(k,2)*dy, ...
        ridge_corr(k), ...
        100*registration_valid_fraction(k), ...
        good_text);

end


% =========================================================
% Build final aligned array
% ==========================================================

fprintf('\nBuilding final aligned array...\n\n');

ny = numel(y_ridge);
nx = numel(x_ridge);

Zridge_aligned = ...
    nan(ny,nx,N);

for k = first_ridge_scan:N

    if isempty(Zaligned_temp{k})
        continue
    end

    Zridge_aligned(:,:,k) = ...
        Zaligned_temp{k};

end


% =========================================================
% Final analysis-quality QC
% ==========================================================

valid_fraction = nan(N,1);
nan_fraction = nan(N,1);
use_for_analysis = false(N,1);

for k = first_ridge_scan:N

    Zk = ...
        Zridge_aligned(:,:,k);

    if all(isnan(Zk(:)))
        continue
    end

    Z_roi = ...
        Zk(iy_corr,ix_corr);

    n_total = ...
        numel(Z_roi);

    n_valid = ...
        sum(isfinite(Z_roi(:)));

    valid_fraction(k) = ...
        n_valid/n_total;

    nan_fraction(k) = ...
        1-valid_fraction(k);

    use_for_analysis(k) = ...
        valid_fraction(k) >= min_valid_fraction && ...
        ridge_corr(k) >= min_corr_for_analysis;

end


% =========================================================
% Print final QC
% ==========================================================

fprintf('\nANALYSIS-QUALITY QC\n');
fprintf('===================\n');

fprintf( ...
    'Reference mode:          %s\n', ...
    reference_mode);

fprintf( ...
    'Required valid coverage: %.0f%%\n', ...
    100*min_valid_fraction);

fprintf( ...
    'Required correlation:    %.2f\n\n', ...
    min_corr_for_analysis);

fprintf( ...
    'Date          Ref       Valid   NaN     Corr    Use\n');

fprintf( ...
    '                         (%%)     (%%)\n');

fprintf( ...
    '----------------------------------------------------\n');

for k = first_ridge_scan:N

    if ~isfinite(valid_fraction(k))

        fprintf( ...
            '%s    ---       ---     ---     ---     NO\n', ...
            datestr(scan_times(k),'yyyy-mm-dd'));

        continue
    end

    if k == ref_idx

        ref_text = 'INITIAL';

    elseif isfinite(ridge_reference_idx(k))

        ref_text = ...
            datestr( ...
            scan_times(ridge_reference_idx(k)), ...
            'mmm dd');

    else

        ref_text = '---';

    end

    if use_for_analysis(k)
        use_text = 'YES';
    else
        use_text = 'NO';
    end

    fprintf( ...
        '%s   %-8s  %5.1f   %5.1f   %5.2f    %s\n', ...
        datestr(scan_times(k),'yyyy-mm-dd'), ...
        ref_text, ...
        100*valid_fraction(k), ...
        100*nan_fraction(k), ...
        ridge_corr(k), ...
        use_text);

end


% =========================================================
% Save
% ==========================================================

save(output_file, ...
    'ridge_id', ...
    'anchor_x', ...
    'anchor_y', ...
    'files', ...
    'x_ridge', ...
    'y_ridge', ...
    'Zridge_aligned', ...
    'scan_times', ...
    'ridge_anchor_points', ...
    'ridge_rot', ...
    'ridge_shift', ...
    'ridge_corr', ...
    'ridge_reference_idx', ...
    'registration_valid_fraction', ...
    'registration_good', ...
    'reference_mode', ...
    'valid_fraction', ...
    'nan_fraction', ...
    'use_for_analysis', ...
    'min_valid_fraction', ...
    'min_corr_for_analysis', ...
    'ridge_corr_x_limits', ...
    'ridge_corr_y_limits', ...
    'work_radius_x_m', ...
    'work_radius_y_m', ...
    'max_shift_m', ...
    'max_shift_x_px', ...
    'max_shift_y_px', ...
    'ref_idx', ...
    'first_ridge_scan', ...
    'coarse_angles', ...
    'fine_angle_range', ...
    'fine_angle_step', ...
    'dx', ...
    'dy', ...
    '-v7.3');

fprintf( ...
    '\nSaved %s final colocation:\n%s\n', ...
    ridge_id, ...
    output_file);


% =========================================================
% Quick QC overview
% ==========================================================

nRows = 3;
nCols = ceil(N/nRows);

fig = figure( ...
    'Units','inches', ...
    'Position',[1 1 13 8], ...
    'Color','w');

% Use the same Crameri Oslo QC palette, independent of MATLAB cwd.
oslo_file = which('oslo.mat');
if isempty(oslo_file)
    oslo_file = fullfile(project_root,'inputs','oslo.mat');
end
assert(isfile(oslo_file),'Missing Oslo colormap: %s',oslo_file);
CM = load(oslo_file,'oslo');
oslo = CM.oslo;

tl = tiledlayout( ...
    fig, ...
    nRows, ...
    nCols, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for k = 1:N

    ax = nexttile(tl);

    if k < first_ridge_scan || ...
       all(isnan(Zridge_aligned(:,:,k)),'all')

        axis(ax,'off');
        continue
    end

    imagesc( ...
        ax, ...
        x_ridge, ...
        y_ridge, ...
        Zridge_aligned(:,:,k));

    colormap(ax,oslo);

    set(ax, ...
        'YDir','normal', ...
        'FontSize',8, ...
        'TickDir','out');

    axis(ax,'image');

    plot_margin_m = 20;

    xlim(ax,[ ...
        ridge_corr_x_limits(1)-plot_margin_m, ...
        ridge_corr_x_limits(2)+plot_margin_m]);

    ylim(ax,[ ...
        ridge_corr_y_limits(1)-plot_margin_m, ...
        ridge_corr_y_limits(2)+plot_margin_m]);

    clim(ax,[0 1.5]);

    if use_for_analysis(k)
        qc_flag = 'USE';
    else
        qc_flag = 'EXCLUDE';
    end

    if k == ref_idx

        ref_text = 'initial';

    elseif isfinite(ridge_reference_idx(k))

        ref_text = ...
            datestr( ...
            scan_times(ridge_reference_idx(k)), ...
            'mmm dd');

    else

        ref_text = '---';

    end

    title(ax, ...
        sprintf('%s | %s | C=%.2f | Valid=%.0f%%', ...
        datestr(scan_times(k),'dd mmm'), ...
        qc_flag, ...
        ridge_corr(k), ...
        100*valid_fraction(k)), ...
        'FontWeight','normal', ...
        'FontSize',7);

    hold(ax,'on');

    rectangle( ...
        ax, ...
        'Position',[ ...
        ridge_corr_x_limits(1), ...
        ridge_corr_y_limits(1), ...
        diff(ridge_corr_x_limits), ...
        diff(ridge_corr_y_limits)], ...
        'EdgeColor','r', ...
        'LineWidth',1.0);

    hold(ax,'off');

end

cb = colorbar;
cb.Layout.Tile = 'east';

ylabel(cb,'Snow freeboard (m)');

toc


% =========================================================
% Functions
% ==========================================================

function B = replace_nans_with_median(A)

    good = isfinite(A);

    if ~any(good(:))
        error('Patch contains no finite data.');
    end

    med = median(A(good));

    B = A;

    B(~good) = med;

end


function [cmax,shift] = ...
    best_limited_correlation_xy( ...
    C, ...
    template_size, ...
    max_shift_x, ...
    max_shift_y)

    % Zero-shift location in normxcorr2 result
    x0 = template_size(2);
    y0 = template_size(1);

    x1 = ...
        max(1,x0-max_shift_x);

    x2 = ...
        min(size(C,2),x0+max_shift_x);

    y1 = ...
        max(1,y0-max_shift_y);

    y2 = ...
        min(size(C,1),y0+max_shift_y);

    Csmall = ...
        C(y1:y2,x1:x2);

    % Ignore any non-finite correlation values
    Csearch = Csmall;
    Csearch(~isfinite(Csearch)) = -Inf;

    [cmax,imax] = ...
        max(Csearch(:));

    if ~isfinite(cmax)

        cmax = NaN;
        shift = [NaN NaN];
        return

    end

    [iy,ix] = ...
        ind2sub(size(Csearch),imax);

    xpeak = ...
        x1+ix-1;

    ypeak = ...
        y1+iy-1;

    shift = [ ...
        xpeak-x0, ...
        ypeak-y0];

end