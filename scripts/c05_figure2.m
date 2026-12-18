function c05_figure2()
% Figure 3: Seasonal evolution of ridge R1 from aligned ALS and ROV surveys.

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.00000;
sty.height       = 8.500;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 8;
sty.label        = 9;
sty.title        = 9;
sty.legend       = 8;
sty.panel        = 9;
sty.annotation   = 8;
sty.colorbar     = 8;
sty.insetTick    = 8;
sty.insetLabel   = 9;
sty.denseLegend  = 7.5;
sty.budgetNote   = 8.5;
sty.detailTick   = 9;

root = fileparts(fileparts(mfilename('fullpath')));
alsFile = fullfile(root,'processed','r1_als_aligned_rebuilt.mat');
rovFile = fullfile(root,'processed','r1_rov_registered_rebuilt.mat');
assert(isfile(alsFile) && isfile(rovFile), ...
    'Run run_r1 first to reconstruct the ALS and ROV survey grids.');
A = load(alsFile,'fb_fr','fb_fr_aligned','t','h_mod','x_reg','y_reg');
fb_fr=A.fb_fr; fb_fr_aligned=A.fb_fr_aligned;
t=A.t; h_mod=A.h_mod; x_reg=A.x_reg; y_reg=A.y_reg;
clear A;
% ---- Load data ----
x = x_reg;
y = y_reg;
% Dimensions
[n_y, n_x, n_scan] = size(fb_fr_aligned);
% ---- Preallocate ridge metrics ----
[max_vals, max_idx, x_max, x_left_all, x_right_all, ...
 ridge_width, ridge_width_pikes, ridge_width_modal, ...
 ridge_width_modal_pikes, avg_height_within_width, ...
 avg_height_within_width_modal] = ...
    deal(nan(n_y, n_scan));
% Pike threshold
pike_threshold = h_mod + 0.6;
% Restrict crest search
x_mask = (x_reg >= -10) & (x_reg <= 10);
% Centered x-grid (same resolution as original)
x_center = x_reg - mean(x_reg);
% Per-scan storage of centered pike cross-sections
centered_profiles_scan = cell(n_scan,1);
% ================= MAIN LOOP =================
for k = 1:n_scan
    for j = 1:n_y
        row_data = fb_fr_aligned(j,:,k);
        if all(isnan(row_data))
            continue
        end
        % ---- Crest detection ----
        masked_data = row_data;
        masked_data(~x_mask) = -Inf;
        [max_val, idx_peak] = max(masked_data);
        if ~isfinite(max_val)
            continue
        end
        max_vals(j,k) = max_val;
        max_idx(j,k)  = idx_peak;
        x_max(j,k)    = x_reg(idx_peak);
        % ---- Sail width: modal freeboard + 0.45 m (Figure 3 method) ----
        % Follow the connected sail around each detected crest. Interpolate
        % between neighboring samples at the threshold crossing.
        width_threshold = h_mod(k) + 0.45;
        if isfinite(width_threshold) && max_val > width_threshold
            idxL = idx_peak;
            while idxL > 1 && isfinite(row_data(idxL-1)) && ...
                    row_data(idxL-1) > width_threshold
                idxL = idxL - 1;
            end
            idxR = idx_peak;
            while idxR < n_x && isfinite(row_data(idxR+1)) && ...
                    row_data(idxR+1) > width_threshold
                idxR = idxR + 1;
            end
            % Require threshold crossings on both sides; do not substitute
            % the profile boundaries or NaN gaps for sail edges.
            hasLeft = idxL > 1;
            hasRight = idxR < n_x;
            if hasLeft && hasRight && ...
                    isfinite(row_data(idxL-1)) && ...
                    isfinite(row_data(idxR+1)) && ...
                    row_data(idxL-1) <= width_threshold && ...
                    row_data(idxR+1) <= width_threshold
                xL = x_reg(idxL-1) + ...
                    (width_threshold-row_data(idxL-1)) * ...
                    (x_reg(idxL)-x_reg(idxL-1)) / ...
                    (row_data(idxL)-row_data(idxL-1));
                xR = x_reg(idxR) + ...
                    (width_threshold-row_data(idxR)) * ...
                    (x_reg(idxR+1)-x_reg(idxR)) / ...
                    (row_data(idxR+1)-row_data(idxR));
                x_left_all(j,k) = xL;
                x_right_all(j,k) = xR;
                ridge_width(j,k) = xR-xL;
                ridge_width_modal(j,k) = ridge_width(j,k);
                avg_height_within_width(j,k) = ...
                    mean(row_data(idxL:idxR),'omitnan');
                avg_height_within_width_modal(j,k) = ...
                    avg_height_within_width(j,k);
            end
        end
        % ---- Pike-only logic (shared threshold) ----
        if max_val > pike_threshold(k)
            ridge_width_pikes(j,k) = ridge_width(j,k);
            % Same fixed-threshold width for pikes
            ridge_width_modal_pikes(j,k) = ridge_width_modal(j,k);
            % ---- Crest-centered profile ----
            x_shifted = x_reg - x_max(j,k);
            row_centered = interp1( ...
                x_shifted, row_data, x_center, 'linear', NaN);
            centered_profiles_scan{k}(end+1,:) = row_centered;
        end
    end
end
% ---- Average ridge parameters ----
avg_ridge_width_pikes_modal = ...
    mean(ridge_width_modal_pikes,1,'omitnan');
% Representative sail edges relative to each cross-section crest.
% The new mean-edge positions are display-only and match the existing
% mean cross-sectional sail width shown in the panel-(c) inset.
% The previously calculated median_edge_width is left unchanged.
mean_left_edge = nan(1,n_scan);
mean_right_edge = nan(1,n_scan);
median_edge_width = nan(1,n_scan);
for k = 1:n_scan
    valid = isfinite(ridge_width_modal_pikes(:,k)) & ...
            ridge_width_modal_pikes(:,k) > 0 & ...
            isfinite(x_left_all(:,k)) & ...
            isfinite(x_right_all(:,k)) & ...
            isfinite(x_max(:,k));
    if nnz(valid) < 2
        continue
    end
    left_relative  = x_left_all(valid,k)  - x_max(valid,k);
    right_relative = x_right_all(valid,k) - x_max(valid,k);
    median_edge_width(k) = median(right_relative) - median(left_relative);
    mean_left_edge(k)  = mean(left_relative);
    mean_right_edge(k) = mean(right_relative);
end
% Representative sail width, consistent with the tracked-ridge analysis.
% The original mean cross-sectional width remains available for comparison.
sail_width = avg_ridge_width_pikes_modal;
avg_ridge_height_modal = ...
    mean(avg_height_within_width_modal,1,'omitnan');
avg_peak_height = ...
    mean(max_vals,1,'omitnan');
% ---- Average centered cross-section per scan ----
avg_centered_cross_section_scan = nan(n_scan, numel(x_center));
for k = 1:n_scan
    if ~isempty(centered_profiles_scan{k})
        avg_centered_cross_section_scan(k,:) = ...
            mean(centered_profiles_scan{k}, 1, 'omitnan');
    end
end
% ridge draft data from ROV
R = load(rovFile,'d_fr_reg','x_rov_reg','y_rov_reg','t_ROV');
d_fr_reg=R.d_fr_reg; x_rov_reg=R.x_rov_reg; y_rov_reg=R.y_rov_reg;
t_ROV = R.t_ROV;
clear R;
nROV = numel(t_ROV);
cor = [0 0.03 0.375 -0.1075 0.4 0.0375 -0.04 -0.1575 0.10];
assert(numel(cor)==nROV,'ROV correction count does not match survey count.');
% smoothing
step = 6; B = ones(step)/step^2; % smoothing parameters
for i = 1:nROV
    d_fr_sm(:,:,i) = conv2(d_fr_reg(:,:,i)+cor(i),B,'same');
end
keel_area = nan(length(y_rov_reg),nROV);
for i = 1:nROV % scans
    for j = 1:length(y_rov_reg) % cross-sections
        z = -d_fr_sm(j,:,i);
        z_clean = z; z_clean(x_rov_reg < -25) = NaN; z_clean(x_rov_reg > 15) = NaN; % removing other ridges
        [d_max(j,i),idx(j)] = min(z_clean); % maximum draft index
        [N,edges] = histcounts(z(idx(j)-150:idx(j)-30),'BinWidth',0.2); [~,ix] = max(N); h_left = min([edges(ix) -0.5]); h_left = max([h_left -3.0]); % level ice to the left
        [N,edges] = histcounts(z(idx(j)+30:idx(j)+150),'BinWidth',0.2); [~,ix] = max(N); h_right = min([edges(ix) -0.5]); h_right = max([h_right -3.0]); % level ice to the right
        h_li(j,i) = h_left; h_li_left(j,i) = h_left; h_li_right(j,i) = h_right;
        first_left_idx = idx(j) - find(flip(z(idx(j)-150:idx(j))) > h_left-0.5,1,'first'); % ice thinner than threshold, left
        first_right_idx = idx(j) + find(z(idx(j):idx(j)+150) > h_right-0.5,1,'first'); % ice thinner than threshold, right
        min_left_idx_1 = find(diff(flip(z(first_left_idx-90:first_left_idx))) < 0,1,'first');
        min_left_idx_3 = find(flip(z(first_left_idx-90:first_left_idx)) > h_left,1,'first');
        min_right_idx_1 = find(diff((z(first_right_idx:first_right_idx+100))) < 0,1,'first');
        min_right_idx_3 = find((z(first_right_idx:first_right_idx+100)) > h_right,1,'first');
        min_left_idx(j,i) = first_left_idx - min([min_left_idx_1 min_left_idx_3]); % ice thinner than threshold, left
        min_right_idx(j,i) = first_right_idx + min([min_right_idx_1 min_right_idx_3]); % ice thinner than threshold, left
        d_avg(j,i) = mean(z(min_left_idx(j,i):min_right_idx(j,i)));
        d_avg_fixed(j,i) = mean(z(min_left_idx(j,1):min_right_idx(j,1)));
        keel_width(j,i) = x_rov_reg(min_right_idx(j,i)) - x_rov_reg(min_left_idx(j,i));
        % Keel cross-sectional area below adjacent level ice.
        % d_fr_sm is positive downward; integrate only excess draft.
        levelDraft = mean([-h_li_left(j,i), -h_li_right(j,i)],'omitnan');
        iKeel = min_left_idx(j,i):min_right_idx(j,i);
        excessDraft = max(d_fr_sm(j,iKeel,i)-levelDraft,0);
        keel_area(j,i) = trapz(x_rov_reg(iKeel),excessDraft);
    end
end
keel_width_mean = mean(keel_width,1,'omitnan');
% Cross-check the independently reconstructed keel statistics before plotting.
% Both scripts use the same registered ROV grids, corrections and edges.
keelMetricsFile = fullfile(root,'processed','r1_keel_metrics.mat');
if ~isfile(keelMetricsFile)
    error('Missing ROV metrics: %s. Run c04_keel_metrics first.',keelMetricsFile);
end
K = load(keelMetricsFile,'keel_width_mean','min_left_idx','min_right_idx');
assert(isequal(size(K.keel_width_mean),size(keel_width_mean)), ...
    'Different number of ROV keel-width estimates in the two scripts.');
widthDifference = keel_width_mean(:)-K.keel_width_mean(:);
edgeMismatchL = nnz(~(min_left_idx==K.min_left_idx | ...
    (isnan(min_left_idx) & isnan(K.min_left_idx))));
edgeMismatchR = nnz(~(min_right_idx==K.min_right_idx | ...
    (isnan(min_right_idx) & isnan(K.min_right_idx))));
fprintf('\nR1 FIGURE 3 -- KEEL WIDTH CHECK\n');
fprintf('Survey   Figure2 (m)   Keel metrics (m)   Delta (m)\n');
for kAudit=1:numel(keel_width_mean)
    fprintf('%3d       %8.3f        %8.3f       %+9.5f\n', ...
        kAudit,keel_width_mean(kAudit),K.keel_width_mean(kAudit),widthDifference(kAudit));
end
fprintf('Left / right keel-edge mismatches: %d / %d\n',edgeMismatchL,edgeMismatchR);
if any(~isfinite(widthDifference)) || ...
        any(abs(widthDifference)>1e-8) || edgeMismatchL>0 || edgeMismatchR>0
    error(['Figure 2 keel geometry differs from c04_keel_metrics. ' ...
        'Inspect the printed per-survey differences before using the figure.']);
end
fprintf('Keel geometry consistency: PASS\n');
clear K kAudit
keel_area_mean = mean(keel_area,1,'omitnan');
keel_draft_mean = mean(d_avg,1,'omitnan');
keel_max_draft_mean = mean(d_max,1,'omitnan');
for i = 1:nROV % scans
    for j = 1:length(y_rov_reg) % cross-sections
        z = -d_fr_sm(j,:,i);
        d_avg_fixed(j,i) = mean(z(round(mean(min_left_idx(j,:))):round(mean(min_right_idx(j,:)))));
    end
    h_left(i) = -mean(h_li_left(:,i)); h_right(i) = -mean(h_li_right(:,i));
end
% ALS freeboard over the existing fixed keel footprint
avg_sail_fb_keel = nan(n_y,n_scan);
for k = 1:n_scan
    for j = 1:n_y
        iL_rov = min_left_idx(j,1);
        iR_rov = min_right_idx(j,1);
        if isnan(iL_rov) || isnan(iR_rov)
            continue
        end
        xL = x_rov_reg(iL_rov);
        xR = x_rov_reg(iR_rov);
        if xL > xR
            tmp = xL;
            xL = xR;
            xR = tmp;
        end
        [~,iL_als] = min(abs(x_reg-xL));
        [~,iR_als] = min(abs(x_reg-xR));
        if iR_als <= iL_als
            continue
        end
        avg_sail_fb_keel(j,k) = mean( ...
            fb_fr_aligned(j,iL_als:iR_als,k), ...
            'omitnan');
    end
end
avg_sail_fb_keel_scan = ...
    mean(avg_sail_fb_keel,1,'omitnan');
clear B edges first_left_idx first_right_idx i ix idx j min_left_idx_1 min_left_idx_3 min_right_idx_1 min_right_idx_3 N step z z_clean h_li h_li_left h_li_right d_max d_avg_fixed h_right h_left
% Figure: Fort Ridge snow accumulation
% close all; clc
% Settings
i0 = 1;              % initial ALS survey and reference surface
i1 = 12;             % final ALS survey
j0 = 1;              % initial ROV survey
j1 = nROV;           % final ROV survey
n = n_scan;
sw = 12;             % sail-edge smoothing window
crestThreshold = 0.6; % crest threshold above modal freeboard (m)
% Uniform-sinking correction is defined below from observed crest sinking.
rho_w = 1024;             % seawater density (kg m^-3)
% Mallett date-dependent snow density for the final ALS survey.
snowYear = year(t(i1));
if month(t(i1)) < 8
    snowYear = snowYear - 1;
end
aug1 = datetime(snowYear,8,1);
tA1 = days(t(i1)-aug1);
rho_s = 0.35*tA1 + 239.78; % snow density (kg m^-3)
% Free-floating hydrostatic end-member:
% effective snow storage = visible positive surface change * hydroFactor
hydroFactor = rho_w/(rho_w-rho_s);
showKeel = [1 5 7];  % representative ROV surveys
xLimits = [-25 25];
xKeelLimits = [-25 45];
% Original, publication-style colormaps are kept in one project directory.
% The MAT files must contain variables named oslo, broc and managua100.
colorDir = fullfile(root,'inputs');
oslo = r1_load_colormap(fullfile(colorDir,'oslo.mat'),'oslo');
broc = r1_load_colormap(fullfile(colorDir,'broc.mat'),'broc');
managua100 = flipud(r1_load_colormap( ...
    fullfile(colorDir,'managua100.mat'),'managua100'));
orange = [0.8500 0.3250 0.0980];
% Processing
% Use the first ALS survey as the reference, consistent with panel (a).
referenceSurface = fb_fr_aligned(:,:,i0);
df = fb_fr_aligned(:,:,i1) - referenceSurface;
crest = smooth(x_max(:,i0),5);
crest(max_vals(:,i0) <= h_mod(i0)+crestThreshold) = NaN;
left0  = smooth(x_left_all(:,i0),sw);
right0 = smooth(x_right_all(:,i0),sw);
left1  = smooth(x_left_all(:,i1),sw);
right1 = smooth(x_right_all(:,i1),sw);
% Mean keel edges from all ROV surveys, using the existing keel-edge
% definition min_left_idx / min_right_idx. These are shown only as a
% light spatial reference in panel a.
keelLeftCoords = nan(size(min_left_idx));
keelRightCoords = nan(size(min_right_idx));
validLeftIdx = isfinite(min_left_idx) & ...
    min_left_idx >= 1 & min_left_idx <= numel(x_rov_reg);
validRightIdx = isfinite(min_right_idx) & ...
    min_right_idx >= 1 & min_right_idx <= numel(x_rov_reg);
keelLeftCoords(validLeftIdx) = x_rov_reg(round(min_left_idx(validLeftIdx)));
keelRightCoords(validRightIdx) = x_rov_reg(round(min_right_idx(validRightIdx)));
keelLeftMeanMap = smooth(mean(keelLeftCoords,2,'omitnan'),sw);
keelRightMeanMap = smooth(mean(keelRightCoords,2,'omitnan'),sw);
profile0 = avg_centered_cross_section_scan(i0,:);
profile1 = avg_centered_cross_section_scan(i1,:);
dfProfile = profile1-profile0;
% Use measured crest sinking for the uniform-sinking scenario.
observedLocalSink = max(0, ...
    avg_peak_height(i0)-avg_peak_height(i1));
% Hydrostatic effective snow accumulation profile.
% Only positive ALS surface change is interpreted as added snow storage.
% The quantity can include snow above blocks and snow filling unresolved
% voids/depressions within the ridge rubble.
visibleProfile = max(dfProfile,0);
snowAccHydro = visibleProfile*hydroFactor;
% Sensitivity scenario: apply the measured mean crest sinking
% uniformly across the ridge profile.
snowAccUniformSink = max(dfProfile + observedLocalSink,0);
% Map of positive visible ALS change and hydrostatically corrected
% effective snow accumulation.
visibleAccMap = max(df,0);
snowAccMap = visibleAccMap*hydroFactor;
% =========================================================
% SNOW ACCUMULATION DISTRIBUTION WITHIN R1 KEEL FOOTPRINT
%
% Three non-overlapping regions:
% 1. Initial sail
% 2. Widened sail (final sail excluding initial sail)
% 3. Outer flanks (keel footprint excluding final sail)
%
% Sail boundaries: modal freeboard + 0.45 m
% Snow accumulation: hydrostatically corrected
% =========================================================
snow_initial = 0;
snow_widened = 0;
snow_flanks  = 0;
for j = 1:n_y
    % Fixed keel boundaries from first ROV survey
    iL = min_left_idx(j,1);
    iR = min_right_idx(j,1);
    if ~isfinite(iL) || ~isfinite(iR)
        continue
    end
    xKeelL = x_rov_reg(round(iL));
    xKeelR = x_rov_reg(round(iR));
    % Initial and final sail boundaries
    xInitL = x_left_all(j,i0);
    xInitR = x_right_all(j,i0);
    xFinalL = x_left_all(j,i1);
    xFinalR = x_right_all(j,i1);
    if any(~isfinite([xInitL xInitR xFinalL xFinalR]))
        continue
    end
    % Use the ALS grid
    xrow = x_reg(:)';
    snowrow = snowAccMap(j,:);
    % Restrict to fixed keel footprint
    keelMask = xrow >= min(xKeelL,xKeelR) & ...
               xrow <= max(xKeelL,xKeelR);
    % Sail masks
    initialMask = xrow >= xInitL & xrow <= xInitR;
    finalMask = xrow >= xFinalL & xrow <= xFinalR;
    % Three exclusive regions
    mask1 = keelMask & initialMask;
    mask2 = keelMask & finalMask & ~initialMask;
    mask3 = keelMask & ~initialMask & ~finalMask;
    % Integrate hydrostatic accumulation along x
    dx = median(diff(xrow));
    valid = isfinite(snowrow);
    snow_initial = snow_initial + ...
        sum(snowrow(mask1 & valid))*dx;
    snow_widened = snow_widened + ...
        sum(snowrow(mask2 & valid))*dx;
    snow_flanks = snow_flanks + ...
        sum(snowrow(mask3 & valid))*dx;
end
% Calculate percentages
snow_total = snow_initial + snow_widened + snow_flanks;
pct_initial = 100*snow_initial/snow_total;
pct_widened = 100*snow_widened/snow_total;
pct_flanks  = 100*snow_flanks/snow_total;
fprintf('\n============================================\n');
fprintf('R1 SNOW ACCUMULATION DISTRIBUTION\n');
fprintf('Sail width threshold: mode + 0.45 m\n');
fprintf('============================================\n');
fprintf('Initial sail:  %.1f %%\n',pct_initial);
fprintf('Widened sail: %.1f %%\n',pct_widened);
fprintf('Outer flanks: %.1f %%\n',pct_flanks);
fprintf('TOTAL:        %.1f %%\n', ...
    pct_initial+pct_widened+pct_flanks);
% =========================================================
% R1 SNOW ACCUMULATION WITHIN FIXED 30 M
% Comparison with the tracked-ridge analysis (Figure 5)
% =========================================================
% Crest-centered window: -15 to +15 m
inside30 = abs(x_center) <= 15;
x30 = x_center(inside30);
% Already calculated crest-centered profiles
visible30 = visibleProfile(inside30);
hydro30 = snowAccHydro(inside30);
uniform30 = snowAccUniformSink(inside30);
% Require complete valid profiles
if all(isfinite(visible30)) && ...
   all(isfinite(hydro30)) && ...
   all(isfinite(uniform30))
    mean30_visible = trapz(x30,visible30)/30;
    mean30_hydro = trapz(x30,hydro30)/30;
    mean30_uniform = trapz(x30,uniform30)/30;
else
    mean30_visible = NaN;
    mean30_hydro = NaN;
    mean30_uniform = NaN;
end
fprintf('\n============================================\n');
fprintf('R1 SNOW ACCUMULATION WITHIN 30 M\n');
fprintf('============================================\n');
fprintf('No correction:    %.3f m\n',mean30_visible);
fprintf('Hydrostatic:      %.3f m\n',mean30_hydro);
fprintf('Uniform sinking:  %.3f m\n',mean30_uniform);
% Mean accumulation over the fixed measured keel footprint.
% Calculate each cross-ridge section first, then average valid sections.
visibleMeanSection = nan(n_y,1);
hydroMeanSection = nan(n_y,1);
visibleAreaSection = nan(n_y,1);
hydroAreaSection = nan(n_y,1);
keelWidthSection = nan(n_y,1);
for j = 1:n_y
    iL_rov = min_left_idx(j,1);
    iR_rov = min_right_idx(j,1);
    if ~isfinite(iL_rov) || ~isfinite(iR_rov)
        continue
    end
    xL = x_rov_reg(round(iL_rov));
    xR = x_rov_reg(round(iR_rov));
    if xL > xR
        tmp = xL;
        xL = xR;
        xR = tmp;
    end
    [~,iL_als] = min(abs(x_reg-xL));
    [~,iR_als] = min(abs(x_reg-xR));
    if iR_als <= iL_als
        continue
    end
    xSection = x_reg(iL_als:iR_als);
    visibleSection = visibleAccMap(j,iL_als:iR_als);
    hydroSection = snowAccMap(j,iL_als:iR_als);
    validSection = isfinite(xSection) & isfinite(visibleSection);
    if nnz(validSection) < 2
        continue
    end
    xValid = xSection(validSection);
    visibleValid = visibleSection(validSection);
    hydroValid = hydroSection(validSection);
    widthNow = xValid(end)-xValid(1);
    if widthNow <= 0
        continue
    end
    visibleAreaSection(j) = trapz(xValid,visibleValid);
    hydroAreaSection(j) = trapz(xValid,hydroValid);
    keelWidthSection(j) = widthNow;
    visibleMeanSection(j) = visibleAreaSection(j)/widthNow;
    hydroMeanSection(j) = hydroAreaSection(j)/widthNow;
end
visibleAccKeel = mean(visibleMeanSection,'omitnan');
snowAccKeel = mean(hydroMeanSection,'omitnan');
loadDerivedSink = snowAccKeel-visibleAccKeel;
% Whole-ridge comparison using the observed local displacement uniformly.
% As for the hydrostatic estimate, negative inferred accumulation is set to zero.
uniformMeanSection = nan(n_y,1);
for j = 1:n_y
    iL_rov = min_left_idx(j,1);
    iR_rov = min_right_idx(j,1);
    if ~isfinite(iL_rov) || ~isfinite(iR_rov)
        continue
    end
    xL = x_rov_reg(round(iL_rov));
    xR = x_rov_reg(round(iR_rov));
    if xL > xR
        tmp = xL;
        xL = xR;
        xR = tmp;
    end
    [~,iL_als] = min(abs(x_reg-xL));
    [~,iR_als] = min(abs(x_reg-xR));
    if iR_als <= iL_als
        continue
    end
    uniformSection = max( ...
        fb_fr_aligned(j,iL_als:iR_als,i1) - ...
        referenceSurface(j,iL_als:iR_als) + ...
        observedLocalSink,0);
    xSection = x_reg(iL_als:iR_als);
    validSection = isfinite(xSection) & isfinite(uniformSection);
    if nnz(validSection) < 2
        continue
    end
    xValid = xSection(validSection);
    uniformValid = uniformSection(validSection);
    widthNow = xValid(end)-xValid(1);
    if widthNow <= 0
        continue
    end
    uniformMeanSection(j) = trapz(xValid,uniformValid)/widthNow;
end
uniformSinkAccKeel = mean(uniformMeanSection,'omitnan');
ridgeSectionMask = ...
    isfinite(max_vals(:,i0)) & ...
    max_vals(:,i0) > h_mod(i0) + crestThreshold;
ridgeSectionMask = ridgeSectionMask(:);
maxSnowAccSection = nan(n_y,1);
highSnowAccSection = nan(n_y,1);
for j = 1:n_y
    % Exclude sections not classified as ridge sections
    if ~ridgeSectionMask(j)
        continue
    end
    iL_rov = min_left_idx(j,1);
    iR_rov = min_right_idx(j,1);
    if ~isfinite(iL_rov) || ~isfinite(iR_rov)
        continue
    end
    xL = x_rov_reg(round(iL_rov));
    xR = x_rov_reg(round(iR_rov));
    if xL > xR
        tmp = xL;
        xL = xR;
        xR = tmp;
    end
    [~,iL_als] = min(abs(x_reg-xL));
    [~,iR_als] = min(abs(x_reg-xR));
    if iR_als <= iL_als
        continue
    end
    sectionAcc = snowAccMap(j,iL_als:iR_als);
    sectionAcc = sectionAcc(isfinite(sectionAcc));
if ~isempty(sectionAcc)
    maxSnowAccSection(j) = max(sectionAcc);
    highSnowAccSection(j) = prctile(sectionAcc,95);
end
end
meanMaxSnowAccSection = mean(maxSnowAccSection,'omitnan');
medianMaxSnowAccSection = median(maxSnowAccSection,'omitnan');
meanHighSnowAccSection = mean(highSnowAccSection,'omitnan');
medianHighSnowAccSection = median(highSnowAccSection,'omitnan');
crestFreeboardChange = ...
    avg_peak_height(i1)-avg_peak_height(i0);
% Sail and keel edges in the crest-centred coordinates of panel d.
% No new edge definition is introduced here:
%   sail = x_left_all / x_right_all at modal freeboard + 0.45 m;
%   keel = min_left_idx / min_right_idx from the ROV profiles.
% Final ALS sail edges relative to each detected final crest
validSail1 = ...
    max_vals(:,i1) > h_mod(i1)+crestThreshold & ...
    isfinite(x_max(:,i1)) & ...
    isfinite(x_left_all(:,i1)) & ...
    isfinite(x_right_all(:,i1));
sailLeft1 = x_left_all(validSail1,i1) - x_max(validSail1,i1);
sailRight1 = x_right_all(validSail1,i1) - x_max(validSail1,i1);
xSailLeft = median(sailLeft1,'omitnan');
xSailRight = median(sailRight1,'omitnan');
% First observed ROV keel edges relative to the nearest ALS sail crest
[~,kALS0] = min(abs(t-t_ROV(j0)));
crestKeel0 = smooth(x_max(:,kALS0),5);
crestKeel0(max_vals(:,kALS0) <= h_mod(kALS0)+crestThreshold) = NaN;
crestKeel0 = interp1(y,crestKeel0,y_rov_reg,'linear',NaN);
% Force all cross-section quantities to column vectors. y_rov_reg can be a
% row vector, which otherwise causes implicit expansion and creates a 2-D
% logical mask when combined with min_left_idx(:,j0).
crestKeel0 = crestKeel0(:);
leftIdx0 = min_left_idx(:,j0);
rightIdx0 = min_right_idx(:,j0);
validKeel0 = ...
    isfinite(crestKeel0) & ...
    isfinite(leftIdx0) & ...
    isfinite(rightIdx0);
leftIdx0 = round(leftIdx0(validKeel0));
rightIdx0 = round(rightIdx0(validKeel0));
crestKeel0Valid = crestKeel0(validKeel0);
keelLeft0 = x_rov_reg(leftIdx0(:));
keelLeft0 = keelLeft0(:) - crestKeel0Valid(:);
keelRight0 = x_rov_reg(rightIdx0(:));
keelRight0 = keelRight0(:) - crestKeel0Valid(:);
xKeelLeft = median(keelLeft0,'omitnan');
xKeelRight = median(keelRight0,'omitnan');
inside = x_center >= xKeelLeft & x_center <= xKeelRight;
outsideLeft = x_center < xKeelLeft;
outsideRight = x_center > xKeelRight;
validSnow = inside & isfinite(snowAccHydro);
startMonth = dateshift(min(t(1:n)),'start','month');
endMonth = dateshift(max(t(1:n))+calmonths(1),'start','month');
months = startMonth:calmonths(1):endMonth;
% Crest-centred keel profiles, using the same registration as panel c.
% Each ROV cross-section is shifted by the corresponding ALS sail crest;
% the keel minimum is not used for centring.
dxKeel = median(diff(x_rov_reg),'omitnan');
xKeelCenter = xKeelLimits(1):dxKeel:xKeelLimits(2);
avg_centered_keel_scan = nan(numel(t_ROV),numel(xKeelCenter));
for i = 1:numel(t_ROV)
    [~,kALS] = min(abs(t-t_ROV(i)));
    crestROV = smooth(x_max(:,kALS),5);
    crestROV(max_vals(:,kALS) <= h_mod(kALS)+crestThreshold) = NaN;
    crestROV = interp1(y,crestROV,y_rov_reg,'linear',NaN);
    centeredKeel = nan(numel(y_rov_reg),numel(xKeelCenter));
    for j = 1:numel(y_rov_reg)
        if ~isfinite(crestROV(j))
            continue
        end
        keelSection = -d_fr_sm(j,:,i);
        xShifted = x_rov_reg-crestROV(j);
        centeredKeel(j,:) = interp1( ...
            xShifted,keelSection,xKeelCenter,'linear',NaN);
    end
    avg_centered_keel_scan(i,:) = ...
        mean(centeredKeel,1,'omitnan');
end
% Panel-f statistics: stable keel geometry and changing width ratio.
% The main curve extrapolates a constant mean keel width over all ALS dates.
validKeelWidth = isfinite(keel_width_mean);
keelWidthFit = mean(keel_width_mean(validKeelWidth),'omitnan');
keelWidthSD = std(keel_width_mean(validKeelWidth),'omitnan');
% Keel-to-sail width ratio using MEAN pike-section sail width (legacy).
validSailWidth = isfinite(sail_width) & sail_width > 0;
widthRatioFit = nan(size(sail_width));
widthRatioLow = nan(size(sail_width));
widthRatioHigh = nan(size(sail_width));
widthRatioFit(validSailWidth) = keelWidthFit ./ sail_width(validSailWidth);
widthRatioLow(validSailWidth) = ...
    max(keelWidthFit-keelWidthSD,0) ./ sail_width(validSailWidth);
widthRatioHigh(validSailWidth) = ...
    (keelWidthFit+keelWidthSD) ./ sail_width(validSailWidth);
% Observed keel-to-sail width ratios at the nearest ALS surveys.
sailWidthAtROV = nan(size(t_ROV));
for i = 1:numel(t_ROV)
    [~,kALS] = min(abs(t-t_ROV(i)));
    sailWidthAtROV(i) = sail_width(kALS);
end
widthRatioObserved = keel_width_mean(:) ./ sailWidthAtROV(:);
% ROV observation interval used to distinguish interpolation from extrapolation.
tFirstROV = min(t_ROV);
tLastROV = max(t_ROV);
% ALS indices nearest to the first and last ROV surveys
[~,iFirstALS] = min(abs(t-tFirstROV));
[~,iLastALS]  = min(abs(t-tLastROV));
insideROV = false(size(t));
insideROV(iFirstALS:iLastALS) = true;
ratioChange = 100*(widthRatioFit(find(validSailWidth,1,'last')) / ...
    widthRatioFit(find(validSailWidth,1,'first')) - 1);
% Robust mean-keel-draft trend used in the panel-e inset.
meanDraftPositive = -keel_draft_mean(:);
timeKeel = t_ROV(:);
validTrend = isfinite(meanDraftPositive) & ~isnat(timeKeel);
timeKeelTrend = timeKeel(validTrend);
meanDraftTrend = meanDraftPositive(validTrend);
timeDays = days(timeKeelTrend-timeKeelTrend(1));
[robustCoefficients,~] = robustfit(timeDays,meanDraftTrend,'bisquare');
robustFitted = robustCoefficients(1)+robustCoefficients(2)*timeDays;
keelDeepeningShown = robustCoefficients(2)*days( ...
    t_ROV(showKeel(end))-t_ROV(showKeel(1)));
% Values used in the Results text
firstValidWidth = find(validSailWidth,1,'first');
lastValidWidth  = find(validSailWidth,1,'last');
initialSailWidth = sail_width(firstValidWidth);
finalSailWidth   = sail_width(lastValidWidth);
initialWidthRatio = widthRatioFit(firstValidWidth);
finalWidthRatio   = widthRatioFit(lastValidWidth);
ratioReductionFactor = initialWidthRatio/finalWidthRatio;
fprintf('\nR1 RESULTS VALUES\n');
fprintf('-----------------\n');
fprintf('Sail width: %.2f to %.2f m\n', ...
    initialSailWidth,finalSailWidth);
fprintf('Keel width: %.2f +/- %.2f m\n', ...
    keelWidthFit,keelWidthSD);
fprintf('Keel-to-sail ratio: %.2f to %.2f (factor %.2f decrease)\n', ...
    initialWidthRatio,finalWidthRatio,ratioReductionFactor);
fprintf('Crest sinking: %.2f m\n',abs(crestFreeboardChange));
fprintf('Keel sinking: %.2f m\n',keelDeepeningShown);
fprintf('Mean accumulation over keel footprint:\n');
fprintf('  No correction: %.2f m\n',visibleAccKeel);
fprintf('  Hydrostatic correction: %.2f m\n',snowAccKeel);
fprintf('  Uniform sinking: %.2f m\n',uniformSinkAccKeel);
% Plotting
close all
fig = figure('Units','inches','Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl = tiledlayout(fig,3,2, ...
    'TileSpacing','compact', ...
    'Padding','none');
% Panel a: initial freeboard
ax1 = nexttile(tl,1);
contourf(ax1,x,y,fb_fr_aligned(:,:,i0), ...
    0:0.05:2.5,'EdgeColor','none')
colormap(ax1,flipud(oslo))
clim(ax1,[0 2.5])
hold(ax1,'on')
box(ax1,'on')
set(ax1,'FontSize',sty.tick)
hCrest = plot(ax1,crest,y,':', ...
    'Color',orange, ...
    'LineWidth',2);
hInitial = plot(ax1,left0,y,'k:', ...
    'LineWidth',1.5);
plot(ax1,right0,y,'k:', ...
    'LineWidth',1.5, ...
    'HandleVisibility','off')
% Mean keel edges from all ROV surveys
hMeanKeel = plot(ax1,keelLeftMeanMap,y_rov_reg,'--', ...
    'Color',[0.6 0.6 0.6], ...
    'LineWidth',1.0);
plot(ax1,keelRightMeanMap,y_rov_reg,'--', ...
    'Color',[0.6 0.6 0.6], ...
    'LineWidth',1.0, ...
    'HandleVisibility','off')
xlabel(ax1,'x (m)')
ylabel(ax1,'y (m)')
xlim(ax1,xLimits)
legend(ax1,[hCrest hInitial hMeanKeel], ...
    {'Crest','Initial sail','Mean keel'}, ...
    'Location','northwest', ...
    'FontSize',sty.legend)
cb1 = colorbar(ax1);
p1 = ax1.Position;
cb1.Position = [ ...
    p1(1)+0.80*p1(3) ...   % left
    p1(2)+0.12*p1(4) ...   % bottom
    0.025*p1(3) ...        % width
    0.45*p1(4)];            % height
cb1.FontSize = sty.colorbar;
cb1.Color = [0.15 0.15 0.15];
ylabel(cb1,'Freeboard (m)','FontSize',sty.label)
% Panel b: freeboard change relative to the first ALS survey
ax2 = nexttile(tl,2);
contourf(ax2,x,y,df, ...
    -1.0:0.02:1.0,'EdgeColor','none')
colormap(ax2,broc)
clim(ax2,[-1.0 1.0])
hold(ax2,'on')
box(ax2,'on')
set(ax2,'FontSize',sty.tick)
hInitial = plot(ax2,left0,y,'k:', ...
    'LineWidth',1.5);
plot(ax2,right0,y,'k:', ...
    'LineWidth',1.5, ...
    'HandleVisibility','off')
hFinal = plot(ax2,left1,y,'k-', ...
    'LineWidth',1.3);
plot(ax2,right1,y,'k-', ...
    'LineWidth',1.3, ...
    'HandleVisibility','off')
xlabel(ax2,'x (m)')
ylabel(ax2,'y (m)')
xlim(ax2,xLimits)
legend(ax2,[hInitial hFinal], ...
    {'Initial sail','Final sail'}, ...
    'Location','northwest', ...
    'FontSize',sty.legend)
cb2 = colorbar(ax2);
p2 = ax2.Position;
cb2.Position = [ ...
    p2(1)+0.99*p2(3) ...
    p2(2)+0.12*p2(4) ...
    0.025*p2(3) ...
    0.45*p2(4)];
cb2.FontSize = sty.colorbar;
cb2.Color = [0.15 0.15 0.15];
ylabel(cb2,'Freeboard change (m)','FontSize',sty.label)
% Panel c: crest-centred freeboard profiles
ax3 = nexttile(tl,3);
hold(ax3,'on')
box(ax3,'on')
set(ax3,'FontSize',sty.tick)
hProfiles = gobjects(n,1);
profileLabels = strings(n,1);

% Dates with sail-width bars
selectedScans = [1 7 12];
for k = 1:n
    if all(isnan(avg_centered_cross_section_scan(k,:)))
        continue
    end
    ind = round(1 + ...
        (size(managua100,1)-1)*(k-1)/max(n-1,1));
    hProfiles(k) = plot(ax3,x_center, ...
        avg_centered_cross_section_scan(k,:), ...
        'Color',managua100(ind,:), ...
        'LineWidth',0.9);
    profileLabels(k) = string(datestr(t(k),'dd mmm'));

if ismember(k,selectedScans)
    profileLabels(k) = profileLabels(k) + " *";
end
end
validProfiles = isgraphics(hProfiles);
leg = legend(ax3, ...
    hProfiles(validProfiles), ...
    profileLabels(validProfiles), ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',sty.denseLegend);
leg.ItemTokenSize = [16 7];
xlabel(ax3,'Distance from ridge crest (m)')
ylabel(ax3,'Freeboard (m)')
xlim(ax3,xLimits)
ylim(ax3,[0.1 1.8])
yticks(ax3,0.2:0.2:1.8)
% Sail-width bars for three selected surveys
barY = [0.15 0.19 0.23];

for ii = 1:numel(selectedScans)
    kEdge = selectedScans(ii);

    if kEdge < 1 || kEdge > n_scan
        error('ALS scan %d is outside 1:%d.',kEdge,n_scan);
    end

    xL = mean_left_edge(kEdge);
    xR = mean_right_edge(kEdge);

    if ~isfinite(xL) || ~isfinite(xR)
        continue
    end

    ind = round(1+(size(managua100,1)-1)*(kEdge-1)/max(n-1,1));
    col = managua100(ind,:);

    plot(ax3,[xL xR],[barY(ii) barY(ii)],'-', ...
        'Color',col,'LineWidth',1.5,'HandleVisibility','off');

    plot(ax3,[xL xL],[barY(ii)-0.015 barY(ii)+0.015],'-', ...
        'Color',col,'LineWidth',1.5,'HandleVisibility','off');

    plot(ax3,[xR xR],[barY(ii)-0.015 barY(ii)+0.015],'-', ...
        'Color',col,'LineWidth',1.5,'HandleVisibility','off');
end
text(ax3,0,0.24,'Sail width', ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontSize',sty.annotation);
% Mean crest lowering between the initial and final ALS surveys.
text(ax3,0.47,0.83, ...
    sprintf('Crest sinking: %.2f m',abs(crestFreeboardChange)), ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom', ...
    'FontSize',sty.annotation, ...
    'BackgroundColor','w', ...
    'Margin',1);
% Inset: mean cross-sectional sail width
p = ax3.Position;
axInset = axes(fig,'Position',[ ...
    p(1)+0.62*p(3) ...
    p(2)+0.65*p(4) ...
    0.35*p(3) ...
    0.34*p(4)]);
hold(axInset,'on')
box(axInset,'on')
set(axInset,'FontSize',sty.insetTick)
for k = 1:n
    ind = round(1 + ...
        (size(managua100,1)-1)*(k-1)/max(n-1,1));
    col = managua100(ind,:);
    plot(axInset,t(k),sail_width(k),'o', ...
        'MarkerSize',3, ...
        'MarkerFaceColor',col, ...
        'MarkerEdgeColor',col)
end
plot(axInset,t(1:n),sail_width(1:n), ...
    'Color',[0.3 0.3 0.3], ...
    'LineWidth',0.7)
xlim(axInset,[startMonth endMonth+caldays(10)])
widths = sail_width(isfinite(sail_width));
ylim(axInset,[floor(min(widths)-1), ceil(max(widths)+1)])
axInset.XTick = months;
axInset.XTickLabel = cellstr(datestr(months,'mmm'));
ylabel(axInset,'Sail width (m)')
% Panel d: observed change and two accumulation interpretations
ax4 = nexttile(tl,4);
hold(ax4,'on')
box(ax4,'on')
set(ax4,'FontSize',sty.detailTick)
% Direct ALS observation.
hRaw = plot(ax4,x_center,dfProfile,':', ...
    'Color',[0.45 0.45 0.45], ...
    'LineWidth',1.2);
% Preferred hydrostatic snow-load estimate, shown within the fixed keel.
hHydro = plot(ax4,x_center(inside),snowAccHydro(inside),'k-', ...
    'LineWidth',1.6);
yline(ax4,0,':', ...
    'Color',[0.45 0.45 0.45], ...
    'HandleVisibility','off')
% Final fixed-threshold sail edges from x_left_all / x_right_all
xline(ax4,xSailLeft,':', ...
    'Color',[0.55 0.55 0.55], ...
    'LineWidth',0.9, ...
    'HandleVisibility','off')
xline(ax4,xSailRight,':', ...
    'Color',[0.55 0.55 0.55], ...
    'LineWidth',0.9, ...
    'HandleVisibility','off')
% First observed keel edges from min_left_idx / min_right_idx
xline(ax4,xKeelLeft,'--', ...
    'Color',[0.72 0.72 0.72], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
xline(ax4,xKeelRight,'--', ...
    'Color',[0.72 0.72 0.72], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
text(ax4,xSailLeft+0.2,0.43,'Sail edge', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top', ...
    'FontSize',sty.annotation, ...
    'Color',[0.40 0.40 0.40])
text(ax4,xKeelLeft-0.2,-0.16,'Keel edge', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom', ...
    'FontSize',sty.annotation, ...
    'Color',[0.50 0.50 0.50])
text(ax4,0.98,0.96, ...
    sprintf(['Mean over keel footprint\n' ...
             'No correction: %.2f m\n' ...
             'Hydrostatic: %.2f m'], ...
             visibleAccKeel,snowAccKeel), ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','top', ...
    'FontSize',sty.budgetNote, ...
    'BackgroundColor','w', ...
    'Margin',1);
xlabel(ax4,'Distance from ridge crest (m)')
ylabel(ax4,'Snow accumulation (m)')
xlim(ax4,xLimits)
ylim(ax4,[-0.2 0.7])
legend(ax4,[hRaw hHydro], ...
    {'Freeboard change','Hydrostatic'}, ...
    'Location','northwest', ...
    'FontSize',sty.legend)
% Panel e: crest-centred keel profiles
ax5 = nexttile(tl,5);
hold(ax5,'on')
box(ax5,'on')
set(ax5,'FontSize',sty.tick)
hKeel = gobjects(numel(showKeel),1);
for q = 1:numel(showKeel)
    i = showKeel(q);
    ind = round(1+(size(managua100,1)-1)*(i-1)/max(numel(t_ROV)-1,1));
    hKeel(q) = plot(ax5,xKeelCenter,-avg_centered_keel_scan(i,:), ...
        'Color',managua100(ind,:), ...
        'LineWidth',1.3, ...
        'DisplayName',datestr(t_ROV(i),'dd mmm'));
end
xline(ax5,0,':', ...
    'Color',[0.55 0.55 0.55], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
xlabel(ax5,'Distance from ridge crest (m)')
ylabel(ax5,'Keel draft (m)')
xlim(ax5,xKeelLimits)
ylim(ax5,[1.5 5])
set(ax5,'YDir','reverse')
leg5 = legend(ax5,hKeel, ...
    'Location','southwest', ...
    'Box','off', ...
    'FontSize',sty.legend);
leg5.ItemTokenSize = [16 8];
% Inset: mean keel draft and robust trend from all ROV surveys
p5 = ax5.Position;
axKeelInset = axes(fig,'Position',[ ...
    p5(1)+0.62*p5(3) ...
    p5(2)+0.10*p5(4) ...
    0.35*p5(3) ...
    0.34*p5(4)]);
hold(axKeelInset,'on')
box(axKeelInset,'on')
set(axKeelInset,'FontSize',sty.insetTick)
plot(axKeelInset,t_ROV,meanDraftPositive,'o', ...
    'Color',[0.25 0.25 0.25], ...
    'MarkerFaceColor','w', ...
    'MarkerSize',3.5, ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
for q = 1:numel(showKeel)
    i = showKeel(q);
    ind = round(1+(size(managua100,1)-1)*(i-1)/max(numel(t_ROV)-1,1));
    plot(axKeelInset,t_ROV(i),meanDraftPositive(i),'o', ...
        'MarkerSize',5, ...
        'MarkerFaceColor',managua100(ind,:), ...
        'MarkerEdgeColor',managua100(ind,:), ...
        'HandleVisibility','off')
end
plot(axKeelInset,timeKeelTrend,robustFitted,'k--', ...
    'LineWidth',1.0, ...
    'HandleVisibility','off')
ylabel(axKeelInset,'Mean draft (m)')
ylim(axKeelInset,[3.1 3.7])
set(axKeelInset,'YDir','reverse')
xlim(axKeelInset,[min(t_ROV)-days(5) max(t_ROV)+days(5)])
monthTicksKeel = dateshift(min(t_ROV),'end','month'): ...
    calmonths(1):dateshift(max(t_ROV),'end','month');
xticks(axKeelInset,monthTicksKeel)
datetick(axKeelInset,'x','mmm','keeplimits','keepticks')
text(axKeelInset,0.04,0.22, ...
    sprintf('Keel sinking: %.2f m',keelDeepeningShown), ...
    'Units','normalized', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top', ...
    'FontSize',sty.denseLegend)
% Panel f: keel-to-sail width ratio
ax6 = nexttile(tl,6);
hold(ax6,'on')
box(ax6,'on')
set(ax6,'FontSize',sty.tick)
validBand = isfinite(widthRatioLow) & isfinite(widthRatioHigh);
xBand = t(validBand); xBand = xBand(:);
yBandLow = widthRatioLow(validBand); yBandLow = yBandLow(:);
yBandHigh = widthRatioHigh(validBand); yBandHigh = yBandHigh(:);
fill(ax6, ...
    [xBand; flipud(xBand)], ...
    [yBandLow; flipud(yBandHigh)], ...
    [0.88 0.88 0.88], ...
    'EdgeColor','none', ...
    'HandleVisibility','off')
% Dashed line over the full ALS period: constant-keel extrapolation.
hExtrap = plot(ax6,t,widthRatioFit,'k--', ...
    'LineWidth',1.2);
% Solid overlay only where ROV keel observations exist.
hROVPeriod = plot(ax6,t(insideROV),widthRatioFit(insideROV),'k-', ...
    'LineWidth',1.7);
% Ratios calculated from measured keel widths and nearest ALS sail widths.
hRatioObs = plot(ax6,t_ROV,widthRatioObserved,'o', ...
    'Color',[0.35 0.35 0.35], ...
    'MarkerFaceColor','w', ...
    'MarkerSize',4, ...
    'LineWidth',0.8);
xlabel(ax6,'Date')
ylabel(ax6,'Keel width / sail width')
% Show complete nearest months: November to March
xStartRatio = dateshift(min(t),'start','month');
xEndRatio = dateshift(max(t)+calmonths(1),'start','month');
xlim(ax6,[xStartRatio-caldays(3), xEndRatio+caldays(3)])
ratioFinite = [ ...
    widthRatioLow(validBand) ...
    widthRatioHigh(validBand) ...
    widthRatioObserved(isfinite(widthRatioObserved)).'];
if ~isempty(ratioFinite)
    ylim(ax6,[max(0,0.9*min(ratioFinite)) ...
        1.1*max(ratioFinite)])
end
monthTicksRatio = xStartRatio:calmonths(1):xEndRatio;
xticks(ax6,monthTicksRatio)
xticklabels(ax6,cellstr(datestr(monthTicksRatio,'mmm')))
leg6 = legend(ax6,[hExtrap hROVPeriod hRatioObs], ...
{'Constant keel width', ...
 'ROV period', ...
 'Observed ratio'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',sty.legend);
leg6.ItemTokenSize = [30 15];
text(ax6,0.03,0.05, ...
    sprintf('Keel/sail ratio decreased by %.0f%%',abs(ratioChange)), ...
    'Units','normalized', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'FontSize',sty.annotation)
% Explicit axis fonts, independent of automatic label multipliers.
for hAx = [ax1 ax2 ax3 ax4 ax5 ax6]
    hAx.FontUnits = 'points';
    hAx.FontName = sty.fontName;
    hAx.FontSize = sty.tick;
    hAx.XLabel.FontSize = sty.label;
    hAx.YLabel.FontSize = sty.label;
    hAx.Title.FontSize = sty.title;
end
ax4.FontSize = sty.detailTick;
ax4.XLabel.FontSize = sty.label;
ax4.YLabel.FontSize = sty.label;
for hAx = [axInset axKeelInset]
    hAx.FontSize = sty.insetTick;
    hAx.XLabel.FontSize = sty.insetLabel;
    hAx.YLabel.FontSize = sty.insetLabel;
end
% Panel labels
axesList = [ax1 ax2 ax3 ax4 ax5 ax6];
panelLabels = {'(a)','(b)','(c)','(d)','(e)','(f)'};
for k = 1:6
    text(axesList(k),-0.08,1.01,panelLabels{k}, ...
        'Units','normalized', ...
        'FontSize',sty.panel, ...
        'FontWeight','normal', ...
        'Clipping','off')
end
% Export
figureDir = fullfile(root,'figures');
if ~isfolder(figureDir), mkdir(figureDir); end
outputFigure = fullfile(figureDir,'Fig3_R1.png');
exportgraphics(fig,outputFigure,'Resolution',sty.dpi)
fprintf('Figure saved: %s\n',outputFigure);
end
function map = r1_load_colormap(filePath,varName)
% Read an original colormap explicitly, without touching any raw datasets.
if ~isfile(filePath)
    error(['Missing colormap file: %s\n' ...
        'Place oslo.mat, broc.mat and managua100.mat in the project inputs folder.'],filePath);
end
S = load(filePath,varName);
if ~isfield(S,varName)
    error('Colormap %s must contain variable %s.',filePath,varName);
end
map = double(S.(varName));
if ~isnumeric(map) || ~ismatrix(map) || size(map,2)~=3 || ...
        size(map,1)<2 || any(~isfinite(map(:))) || ...
        any(map(:)<0) || any(map(:)>1)
    error('Invalid RGB colormap in %s (expected N-by-3 values in [0,1]).',filePath);
end
end
