
% =========================================================
% A19 - FIGURE 1: TRACKED AND REGIONAL RIDGE MAPS
%
% (a) Tracked ridge analysis regions
% (b) Regional ridge footprint classification
%
% Blue:   sail height < 1 m
% Orange: sail height >= 1 m
%
% INPUTS:
%   A03: processed/ALS_large_colocated
%   A04: processed/ridges
%   Fixed input: inputs/ridge_analysis_regions.mat
%   A06: processed/ridge_statistics
%   A14: processed/regional
%
% OUTPUT:
%   figures/Fig1_map.png
%
% =========================================================

clear; close all;


% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.08573;
sty.height       = 4.939;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Arial';
sty.tick         = 9;
sty.label        = 10;
sty.title        = 10;
sty.legend       = 9;
sty.panel        = 10;
sty.colorbar     = 9;
sty.ridgeLabel   = 7.5;
sty.highlightLabel = 10;

% =========================================================
% SCAN SELECTION
% =========================================================

scan_number = 14;  % 23 April 2020

regional_dates = datetime({ ...
    '20191002','20191020','20191224','20191225', ...
    '20200107','20200121','20200128','20200204', ...
    '20200212','20200217','20200227','20200321', ...
    '20200408','20200423','20200510'}, ...
    'InputFormat','yyyyMMdd');

assert(isscalar(scan_number) && ...
    scan_number>=1 && scan_number<=15 && ...
    scan_number==round(scan_number), ...
    'scan_number must be an integer from 1 to 15.');

target_date = regional_dates(scan_number);
date_string = datestr(target_date,'yyyymmdd');

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

alsDir = fullfile( ...
    projectDir,'processed','ALS_large_colocated');

ridgeDir = fullfile( ...
    projectDir,'processed','ridges');

statsDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

regionsFile = fullfile( ...
    projectDir,'inputs','ridge_analysis_regions.mat');

regionalFile = fullfile( ...
    projectDir,'processed','regional', ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

alsFile = fullfile( ...
    alsDir,['ALS_colocated_' date_string '.mat']);

outputDir = fullfile(projectDir,'figures');

outputPNG = fullfile(outputDir,'Fig1_map.png');

assert(isfile(alsFile),'Missing A03 ALS scan.');
assert(isfile(regionsFile),'Missing A05 regions.');
assert(isfile(regionalFile),'Missing A14 crossings.');

if ~isfolder(outputDir)
    mkdir(outputDir);
end

% =========================================================
% MAP SETTINGS
% =========================================================

map_resolution_m = 2;
block_display_rows = 64;

selected_angle_deg = 0;
angle_tolerance_deg = 1e-4;

transect_spacing_m = 5;
ridge_threshold_m = 0.6;
height_split_m = 1.0;

require_a11_qc = true;
expected_ridges = 43;

freeboard_limits = [0 2.5];
valid_freeboard_range = [-5 8];

% Figure layout
map_size_in = 4.55 * sty.canvasWidth / 12.2;
map_bottom_in = 0.52 * sty.canvasWidth / 12.2;

map_left_a_in = 0.60 * sty.canvasWidth / 12.2;
map_left_b_in = 6.70 * sty.canvasWidth / 12.2;

colorbar_left_in = 5.30 * sty.canvasWidth / 12.2;
colorbar_width_in = 0.14 * sty.canvasWidth / 12.2;

font_name = sty.fontName;
tick_font_size = sty.tick;
axis_label_size = sty.label;
title_font_size = sty.title;
legend_font_size = sty.legend;
ridge_label_size = sty.ridgeLabel;
panel_letter_size = sty.panel;

ridge_line_width = 1.0;
leader_line_width = 0.55;

map_limits_km = [-2.5 2.5];
tick_positions_km = -2.5:1:2.5;

color_low = [0.23 0.59 0.84];
color_high = [0.94 0.57 0.24];

outside_color = [0.98 0.98 0.98];
nodata_color = [0.11 0.14 0.18];

label_background = [0.08 0.10 0.13];

class_colors = [ ...
    1.00 1.00 1.00
    0.82 0.83 0.85
    color_low
    color_high];

fprintf('\n====================================================\n');
fprintf('A19 - FIGURE 1\n');
fprintf('====================================================\n');
fprintf('Date: %s\n',datestr(target_date,'dd mmm yyyy'));

% =========================================================
% LOAD A14 REGIONAL CROSSINGS
% =========================================================

t0 = tic;

A = load(regionalFile, ...
    'CorrectedCrossings','ScanSummaryA1');

C = A.CorrectedCrossings;
S = A.ScanSummaryA1;

scan_dates = dateshift(S.Date(:),'start','day');

assert(numel(scan_dates)==15 && ...
    isequal(sort(scan_dates),sort(regional_dates(:))), ...
    'Regional scan dates inconsistent.');

match = find(scan_dates==target_date);

assert(isscalar(match),'Selected scan absent.');

scan_idx = double(S.ScanIndex(match));

requiredC = { ...
    'ScanIndex','Angle_deg','CrestX_m','CrestY_m', ...
    'WidthFixed_m','Height_m','QCPass'};

assert(all(ismember( ...
    requiredC,C.Properties.VariableNames)), ...
    'A14 crossings lack required variables.');

% Use A1 crossing widths, not orientation-corrected minimum widths.

angle_difference = mod( ...
    double(C.Angle_deg)-selected_angle_deg+90,180)-90;

good = ...
    double(C.ScanIndex)==scan_idx & ...
    abs(angle_difference)<angle_tolerance_deg & ...
    isfinite(C.CrestX_m) & ...
    isfinite(C.CrestY_m) & ...
    isfinite(C.WidthFixed_m) & ...
    C.WidthFixed_m>0 & ...
    isfinite(C.Height_m) & ...
    C.Height_m>=ridge_threshold_m;

if require_a11_qc
    good = good & logical(C.QCPass);
end

C = C(good,:);

assert(~isempty(C),'No valid regional crossings.');

cross_x = double(C.CrestX_m(:));
cross_y = double(C.CrestY_m(:));
cross_w = double(C.WidthFixed_m(:));
cross_h = double(C.Height_m(:));

fprintf('Valid regional crossings: %d\n',numel(cross_h));

clear A C S good

% =========================================================
% LOAD A03 ALS FREEBOARD
%
% Read the 0.5 m source grid at approximately 2 m
% display resolution.
% =========================================================

t0 = tic;

M = matfile(alsFile);

sx = size(M,'x_common');
sy = size(M,'y_common');

if sx(1)==1
    x_full = double(M.x_common(1,1:sx(2)));
else
    x_full = double(M.x_common(1:sx(1),1));
end

if sy(1)==1
    y_full = double(M.y_common(1,1:sy(2)));
else
    y_full = double(M.y_common(1:sy(1),1));
end

x_full = x_full(:);
y_full = y_full(:);

scan_time = M.scan_time;

assert(dateshift(scan_time(1),'start','day')== ...
    target_date,'ALS scan date mismatch.');

dx_native = median(abs(diff(x_full)));
dy_native = median(abs(diff(y_full)));

stride_x = max(1,round(map_resolution_m/dx_native));
stride_y = max(1,round(map_resolution_m/dy_native));

ix = 1:stride_x:numel(x_full);
iy = 1:stride_y:numel(y_full);

x = x_full(ix);
y = y_full(iy);

nx = numel(x);
ny = numel(y);

Z = nan(ny,nx,'single');

local_cols = ix-ix(1)+1;

for k = 1:block_display_rows:ny

    j = min(k+block_display_rows-1,ny);

    r1 = iy(k);
    r2 = iy(j);

    block = M.Zaligned(r1:r2,ix(1):ix(end));

    local_rows = iy(k:j)-r1+1;

    Z(k:j,:) = single(block(local_rows,local_cols));

end

clear block M

if x(2)<x(1)
    x = flipud(x);
    Z = fliplr(Z);
end

if y(2)<y(1)
    y = flipud(y);
    Z = flipud(Z);
end

dx = median(diff(x));
dy = median(diff(y));

xkm = x/1000;
ykm = y/1000;

fprintf('ALS grid: %d x %d\n',nx,ny);

% =========================================================
% LOAD A05 ANALYSIS REGIONS
%
% A05 ALREADY contains the exact ridge-specific
% analysis_x_limits and analysis_y_limits.
%
% =========================================================

A = load(regionsFile,'Regions');

Regions = A.Regions;

assert(numel(Regions)==expected_ridges, ...
    'Expected 43 saved analysis regions.');

clear A

% =========================================================
% LOAD A04 REGISTERED RIDGE POSITIONS
% AND A06 RIDGE HEIGHTS
% =========================================================

t0 = tic;

ridge_labels = cell(expected_ridges,1);

ridge_centers = nan(expected_ridges,2);
ridge_rectangles = nan(expected_ridges,4);

ridge_height_m = nan(expected_ridges,1);
ridge_height_date = NaT(expected_ridges,1);
ridge_anchor_date = NaT(expected_ridges,1);

for rid = 1:expected_ridges

    ridge_id = sprintf('R%d',rid);

    ridgeFile = fullfile( ...
        ridgeDir, ...
        sprintf('%s_final_colocation.mat',ridge_id));

    statsFile = fullfile( ...
        statsDir,sprintf('%s_statistics.mat',ridge_id));

    assert(isfile(ridgeFile), ...
        'Missing A04 file for %s.',ridge_id);

    assert(isfile(statsFile), ...
        'Missing A06 file for %s.',ridge_id);

    G = Regions(rid);

    assert(strcmp(G.status,'COMPLETE'), ...
        '%s A05 geometry incomplete.',ridge_id);

    analysis_x = double(G.analysis_x_limits(:)');
    analysis_y = double(G.analysis_y_limits(:)');

    assert(numel(analysis_x)==2 && ...
        numel(analysis_y)==2 && ...
        diff(analysis_x)>0 && diff(analysis_y)>0, ...
        '%s invalid saved analysis geometry.',ridge_id);

    % -----------------------------------------------------
    % A04 REGISTERED ANCHORS
    % -----------------------------------------------------

    R = load(ridgeFile, ...
        'ridge_anchor_points','scan_times');

    times = R.scan_times(:);
    anchors = double(R.ridge_anchor_points);

    assert(size(anchors,1)==numel(times) && ...
        size(anchors,2)==2, ...
        '%s anchor/time mismatch.',ridge_id);

    valid = all(isfinite(anchors),2) & ~isnat(times);

    assert(any(valid), ...
        '%s has no registered anchors.',ridge_id);

    valid_idx = find(valid);

    offsets = abs(days( ...
        dateshift(times(valid_idx),'start','day') ...
        - target_date));

    [~,nearest] = min(offsets);

    k = valid_idx(nearest);

    center = anchors(k,:);

    % Snap the anchor to native ALS coordinates.
    [~,ix_anchor] = min(abs(x_full-center(1)));
    [~,iy_anchor] = min(abs(y_full-center(2)));

    xc = x_full(ix_anchor);
    yc = y_full(iy_anchor);

    % -----------------------------------------------------
    % A06 SAIL HEIGHT
    % Mean crest freeboard minus modal freeboard.
    % -----------------------------------------------------

    T = load(statsFile, ...
        'scan_times','mean_crest_height', ...
        'modal_freeboard');

    ht = T.scan_times(:);

    sail_height = ...
        double(T.mean_crest_height(:)) - ...
        double(T.modal_freeboard(:));

    valid_height = ...
        ~isnat(ht) & isfinite(sail_height);

    assert(any(valid_height), ...
        '%s has no valid sail-height estimates.',ridge_id);

    height_idx = find(valid_height);

    height_offsets = abs(days( ...
        dateshift(ht(height_idx),'start','day') ...
        - dateshift(times(k),'start','day')));

    [~,nearest_height] = min(height_offsets);

    kh = height_idx(nearest_height);

    this_height = sail_height(kh);

    % -----------------------------------------------------
    % A05 RECTANGLE AT REGISTERED ANCHOR
    % -----------------------------------------------------

    xmin = xc+analysis_x(1);
    xmax = xc+analysis_x(2);

    ymin = yc+analysis_y(1);
    ymax = yc+analysis_y(2);

    rect = [xmin ymin xmax-xmin ymax-ymin];

    assert(all(isfinite(rect)) && ...
        all(rect(3:4)>0), ...
        '%s invalid analysis rectangle.',ridge_id);

    ridge_labels{rid} = ridge_id;

    ridge_centers(rid,:) = [xc yc];
    ridge_rectangles(rid,:) = rect;

    ridge_height_m(rid) = this_height;
    ridge_height_date(rid) = ht(kh);
    ridge_anchor_date(rid) = times(k);

end

% =========================================================
% TRACKED RIDGE HEIGHT CLASSES
% =========================================================

ridge_low = ridge_height_m<height_split_m;
ridge_high = ridge_height_m>=height_split_m;

n_tracked_low = nnz(ridge_low);
n_tracked_high = nnz(ridge_high);

assert(n_tracked_low+n_tracked_high==expected_ridges, ...
    'Incomplete tracked-ridge classification.');

ridge_colors = zeros(expected_ridges,3);

ridge_colors(ridge_low,:) = ...
    repmat(color_low,n_tracked_low,1);

ridge_colors(ridge_high,:) = ...
    repmat(color_high,n_tracked_high,1);

ridge_centers_km = ridge_centers/1000;
ridge_rectangles_km = ridge_rectangles/1000;

height_offset_days = abs(days( ...
    dateshift(ridge_height_date,'start','day') ...
    - target_date));

fprintf('\nTRACKED RIDGES\n');
fprintf('Total: %d\n',expected_ridges);
fprintf('Sail height < 1 m: %d\n',n_tracked_low);
fprintf('Sail height >= 1 m: %d\n',n_tracked_high);
fprintf('Exact-date heights: %d/%d\n', ...
    nnz(height_offset_days==0),expected_ridges);
fprintf('Median height-date offset: %.1f days\n', ...
    median(height_offset_days));

clear x_full y_full

% =========================================================
% LEFT PANEL: ALS FREEBOARD RGB
% =========================================================

t0 = tic;

valid_pixels = ...
    isfinite(Z) & ...
    Z>=valid_freeboard_range(1) & ...
    Z<=valid_freeboard_range(2);

inside_footprint = false(ny,nx);

for c = 1:nx

    rows = find(valid_pixels(:,c));

    if ~isempty(rows)
        inside_footprint(rows(1):rows(end),c) = true;
    end

end

internal_nodata = inside_footprint & ~valid_pixels;
outside_footprint = ~inside_footprint;

cmap = bone(256);
cmap = min(1,max(0,0.08+0.92*cmap));

ncolors = size(cmap,1);

Zscaled = ...
    (double(Z)-freeboard_limits(1)) ...
    /diff(freeboard_limits);

Zscaled = min(1,max(0,Zscaled));
Zscaled(~valid_pixels) = 0;

color_idx = 1+round((ncolors-1)*Zscaled);

cmap_uint8 = uint8(round(255*cmap));

rgb = zeros(ny,nx,3,'uint8');

inside_rgb = uint8(round(255*nodata_color));
outside_rgb = uint8(round(255*outside_color));

for ch = 1:3

    channel = cmap_uint8(color_idx(:),ch);
    channel = reshape(channel,ny,nx);

    channel(internal_nodata) = inside_rgb(ch);
    channel(outside_footprint) = outside_rgb(ch);

    rgb(:,:,ch) = channel;

end

clear Zscaled color_idx
clear internal_nodata outside_footprint
clear inside_footprint valid_pixels

% =========================================================
% RIGHT PANEL: REGIONAL RIDGE CLASSIFICATION
%
% Regional footprint calculation:
%   0-degree regional crossings.
%   Original crossing widths.
%   Rectangle union on display raster.
% =========================================================

t0 = tic;

valid_ice = isfinite(Z);

clear Z

xmin = cross_x-cross_w/2;
xmax = cross_x+cross_w/2;

ymin = cross_y-transect_spacing_m/2;
ymax = cross_y+transect_spacing_m/2;

ix1 = ceil((xmin-x(1))/dx)+1;
ix2 = floor((xmax-x(1))/dx)+1;

iy1 = ceil((ymin-y(1))/dy)+1;
iy2 = floor((ymax-y(1))/dy)+1;

ix1 = max(1,ix1);
ix2 = min(nx,ix2);

iy1 = max(1,iy1);
iy2 = min(ny,iy2);

inside = ix1<=ix2 & iy1<=iy2;

ix1 = ix1(inside);
ix2 = ix2(inside);

iy1 = iy1(inside);
iy2 = iy2(inside);

H = cross_h(inside);

clear cross_x cross_y cross_w cross_h

low = H<height_split_m;
high = H>=height_split_m;

% 0 = missing
% 1 = non-ridge ice
% 2 = sail height <1 m
% 3 = sail height >=1 m

class_map = zeros(ny,nx,'uint8');

class_map(valid_ice) = 1;

mask_low = rectangle_union( ...
    ny,nx, ...
    ix1(low),ix2(low),iy1(low),iy2(low));

class_map(mask_low & valid_ice) = 2;

clear mask_low

mask_high = rectangle_union( ...
    ny,nx, ...
    ix1(high),ix2(high),iy1(high),iy2(high));

class_map(mask_high & valid_ice) = 3;

clear mask_high

n_valid = nnz(valid_ice);
n_low = nnz(class_map==2);
n_high = nnz(class_map==3);

fprintf('\nREGIONAL CLASSIFICATION\n');
fprintf('Ridges 0.6-1 m: %.2f %%\n', ...
    100*n_low/n_valid);
fprintf('Ridges >=1 m: %.2f %%\n', ...
    100*n_high/n_valid);
fprintf('Total sail coverage: %.2f %%\n', ...
    100*(n_low+n_high)/n_valid);

clear valid_ice

% =========================================================
% CREATE TWO-PANEL LAYOUT
% =========================================================

fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'PaperPositionMode','auto', ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');

ax1 = axes(fig, ...
    'Units','inches', ...
    'Position',[map_left_a_in map_bottom_in ...
                map_size_in map_size_in]);

ax2 = axes(fig, ...
    'Units','inches', ...
    'Position',[map_left_b_in map_bottom_in ...
                map_size_in map_size_in]);

% =========================================================
% PANEL (a): TRACKED PRESSURE RIDGES
% =========================================================

image(ax1, ...
    [xkm(1) xkm(end)], ...
    [ykm(1) ykm(end)],rgb);

set(ax1, ...
    'YDir','normal', ...
    'FontName',font_name, ...
    'FontSize',tick_font_size, ...
    'TickDir','in', ...
    'TickLength',[0.012 0.012], ...
    'LineWidth',0.8, ...
    'Box','on', ...
    'Layer','top', ...
    'Color',outside_color);

axis(ax1,'image');

xlim(ax1,map_limits_km);
ylim(ax1,map_limits_km);

xticks(ax1,tick_positions_km);
yticks(ax1,tick_positions_km);

colormap(ax1,cmap);
clim(ax1,freeboard_limits);

hold(ax1,'on');

xlabel(ax1,'x (km)', ...
    'FontSize',axis_label_size);

ylabel(ax1,'y (km)', ...
    'FontSize',axis_label_size);

title(ax1,'Tracked pressure ridges', ...
    'FontWeight','normal', ...
    'FontSize',title_font_size);

% =========================================================
% FREEBOARD COLORBAR
% =========================================================

cb = colorbar(ax1,'eastoutside');

cb.Label.String = 'Snow freeboard (m)';
cb.FontName = font_name;
cb.FontSize = sty.colorbar;
cb.Label.FontSize = axis_label_size;
cb.Ticks = 0:0.5:2.5;

% Restore square map dimensions
set(ax1, ...
    'Units','inches', ...
    'Position',[map_left_a_in map_bottom_in ...
                map_size_in map_size_in]);

cb.Units = 'inches';

cb.Position = [ ...
    colorbar_left_in ...
    map_bottom_in ...
    colorbar_width_in ...
    map_size_in];

% =========================================================
% DRAW TRACKED ANALYSIS RECTANGLES
% =========================================================

for r = 1:expected_ridges

    lw = ridge_line_width;

    if strcmp(ridge_labels{r},'R1')
        lw = 2.2;
    end

    rectangle(ax1, ...
        'Position',ridge_rectangles_km(r,:), ...
        'EdgeColor',ridge_colors(r,:), ...
        'FaceColor','none', ...
        'LineWidth',lw);

end

% =========================================================
% AUTOMATIC LABEL PLACEMENT
% =========================================================

drawnow;

ax_pos = ax1.Position;

x_per_pt = diff(ax1.XLim)/(72*ax_pos(3));
y_per_pt = diff(ax1.YLim)/(72*ax_pos(4));

cx_all = ridge_centers_km(:,1);
cy_all = ridge_centers_km(:,2);

neighbor_distance = hypot( ...
    cx_all-cx_all', ...
    cy_all-cy_all');

crowding = sum(neighbor_distance<0.45,2)-1;

[~,label_order] = sort(crowding,'descend');

occupied_boxes = zeros(0,4);

for j = 1:expected_ridges

    r = label_order(j);

    rect = ridge_rectangles_km(r,:);
    label = ridge_labels{r};

    label_size = ridge_label_size;
    label_weight = 'normal';

    if strcmp(label,'R1')
        label_size = sty.highlightLabel;
        label_weight = 'bold';
    end
    xmin = rect(1);
    ymin = rect(2);

    xmax = xmin+rect(3);
    ymax = ymin+rect(4);

    xc = (xmin+xmax)/2;
    yc = (ymin+ymax)/2;

    label_w = (numel(label)+1.2)* ...
        label_size*0.65*x_per_pt;

    label_h = label_size*1.65*y_per_pt;

    best_score = Inf;
    best_xy = [xc ymax+0.05];

    for gap = [0.02 0.05 0.09 0.14 0.21 0.30 0.42]

        candidates = [ ...
            xc,                  ymax+gap+label_h/2
            xc,                  ymin-gap-label_h/2
            xmax+gap+label_w/2,  yc
            xmin-gap-label_w/2,  yc
            xmax+gap+label_w/2,  ymax+gap+label_h/2
            xmin-gap-label_w/2,  ymax+gap+label_h/2
            xmax+gap+label_w/2,  ymin-gap-label_h/2
            xmin-gap-label_w/2,  ymin-gap-label_h/2];

        for cidx = 1:size(candidates,1)

            tx = candidates(cidx,1);
            ty = candidates(cidx,2);

            box = [ ...
                tx-label_w/2, ...
                ty-label_h/2, ...
                label_w, ...
                label_h];

            if box(1)<ax1.XLim(1) || ...
               box(1)+box(3)>ax1.XLim(2) || ...
               box(2)<ax1.YLim(1) || ...
               box(2)+box(4)>ax1.YLim(2)
                continue
            end

            box_area = label_w*label_h;

            score = 8*hypot(tx-xc,ty-yc);

            % Penalize overlapping labels
            for q = 1:size(occupied_boxes,1)

                overlap = overlapArea( ...
                    box,occupied_boxes(q,:));

                score = score+1500*overlap/box_area;

            end

            % Penalize overlap with ridge regions
            for q = 1:expected_ridges

                overlap = overlapArea( ...
                    box,ridge_rectangles_km(q,:));

                score = score+10*overlap/box_area;

            end

            if score<best_score
                best_score = score;
                best_xy = [tx ty];
            end

        end
    end

    tx = best_xy(1);
    ty = best_xy(2);

    occupied_boxes(end+1,:) = [ ...
        tx-label_w/2, ...
        ty-label_h/2, ...
        label_w, ...
        label_h];

    label_color = ridge_colors(r,:);

    nearest_x = max(xmin,min(tx,xmax));
    nearest_y = max(ymin,min(ty,ymax));

    if hypot(tx-nearest_x,ty-nearest_y)>0.075

        line(ax1, ...
            [nearest_x tx], ...
            [nearest_y ty], ...
            'Color',label_color, ...
            'LineWidth',leader_line_width);

    end

    text(ax1,tx,ty,label, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'FontName',font_name, ...
        'FontSize',label_size, ...
        'FontWeight',label_weight, ...
        'Color',label_color, ...
        'BackgroundColor',label_background, ...
        'Margin',0.5, ...
        'Clipping','on');

end

% =========================================================
% PANEL (a) LEGEND
% =========================================================

h_low = plot(ax1,nan,nan,'s', ...
    'MarkerSize',6, ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',color_low);

h_high = plot(ax1,nan,nan,'s', ...
    'MarkerSize',6, ...
    'MarkerFaceColor','none', ...
    'MarkerEdgeColor',color_high);

lgd1 = legend(ax1,[h_low h_high], ...
    {sprintf('Sail height < 1 m (n=%d)',n_tracked_low), ...
     sprintf('Sail height %s 1 m (n=%d)',char(8805),n_tracked_high)}, ...
    'Location','southwest', ...
    'FontSize',legend_font_size, ...
    'Box','on');

lgd1.Color = label_background;
lgd1.TextColor = [1 1 1];
lgd1.EdgeColor = [0.40 0.40 0.40];

% =========================================================
% PANEL (b): REGIONAL RIDGE CLASSIFICATION
% =========================================================

imagesc(ax2,xkm,ykm,class_map);

set(ax2, ...
    'YDir','normal', ...
    'FontName',font_name, ...
    'FontSize',tick_font_size, ...
    'TickDir','in', ...
    'TickLength',[0.012 0.012], ...
    'LineWidth',0.8, ...
    'Box','on', ...
    'Layer','top');

axis(ax2,'image');

xlim(ax2,map_limits_km);
ylim(ax2,map_limits_km);

xticks(ax2,tick_positions_km);
yticks(ax2,tick_positions_km);

colormap(ax2,class_colors);
clim(ax2,[-0.5 3.5]);

hold(ax2,'on');

xlabel(ax2,'x (km)', ...
    'FontSize',axis_label_size);

ylabel(ax2,'y (km)', ...
    'FontSize',axis_label_size);

title(ax2,'Regional ridge classification', ...
    'FontWeight','normal', ...
    'FontSize',title_font_size);

% =========================================================
% PANEL (b) LEGEND
% =========================================================

h_background = patch(ax2,nan,nan,class_colors(2,:), ...
    'EdgeColor','none');

h_low_b = patch(ax2,nan,nan,color_low, ...
    'EdgeColor','none');

h_high_b = patch(ax2,nan,nan,color_high, ...
    'EdgeColor','none');

lgd2 = legend(ax2, ...
    [h_background h_low_b h_high_b], ...
    {'Ice outside ridge sails', ...
     'Sail height < 1 m', ...
     ['Sail height ' char(8805) ' 1 m']}, ...
    'Location','southwest', ...
    'FontSize',legend_font_size, ...
    'Box','on');

lgd2.Color = [1 1 1];
lgd2.TextColor = [0 0 0];
lgd2.EdgeColor = [0.65 0.65 0.65];

lgd1.ItemTokenSize = [12 8];

% =========================================================
% RESTORE MAP LAYOUT
% =========================================================

set(ax1, ...
    'Units','inches', ...
    'Position',[map_left_a_in map_bottom_in ...
                map_size_in map_size_in]);

set(ax2, ...
    'Units','inches', ...
    'Position',[map_left_b_in map_bottom_in ...
                map_size_in map_size_in]);

% =========================================================
% PANEL LABELS
% =========================================================

text(ax1,-0.10,1.03,'(a)', ...
    'Units','normalized', ...
    'FontSize',panel_letter_size, ...
    'Clipping','off');

text(ax2,-0.10,1.03,'(b)', ...
    'Units','normalized', ...
    'FontSize',panel_letter_size, ...
    'Clipping','off');

% =========================================================
% COMMON DATE TITLE
% =========================================================

annotation(fig,'textbox', ...
    [0.10 0.955 0.80 0.035], ...
    'String',sprintf('MOSAiC regional ALS - %s', ...
        datestr(target_date,'dd mmm yyyy')), ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','middle', ...
    'FontName',font_name, ...
    'FontSize',sty.title, ...
    'EdgeColor','none', ...
    'Interpreter','none');

% Restore map and colorbar positions
set(ax1,'Units','inches', ...
    'Position',[map_left_a_in map_bottom_in ...
                map_size_in map_size_in]);

set(ax2,'Units','inches', ...
    'Position',[map_left_b_in map_bottom_in ...
                map_size_in map_size_in]);

cb.Units = 'inches';

cb.Position = [ ...
    colorbar_left_in ...
    map_bottom_in ...
    colorbar_width_in ...
    map_size_in];

% =========================================================
% SAVE
% =========================================================

exportgraphics(fig,outputPNG, ...
    'Resolution',sty.dpi, ...
    'BackgroundColor','white');
fprintf('\n====================================================\n');
fprintf('A19 - FIGURE 1 COMPLETE\n');
fprintf('====================================================\n');

fprintf('Date: %s\n',datestr(target_date));
fprintf('Tracked ridges: %d\n',expected_ridges);
fprintf('Rasterized regional crossings: %d\n',numel(H));

fprintf('\nSaved:\n%s\n',outputPNG);

% =========================================================
% LOCAL FUNCTION - RECTANGLE UNION
% =========================================================

function mask = rectangle_union(ny,nx,x1,x2,y1,y2)

    if isempty(x1)
        mask = false(ny,nx);
        return
    end

    x1 = x1(:);
    x2 = x2(:);
    y1 = y1(:);
    y2 = y2(:);

    n = numel(x1);

    rr = [y1; y2+1; y1; y2+1];
    cc = [x1; x1; x2+1; x2+1];

    vv = [ ...
         ones(n,1)
        -ones(n,1)
        -ones(n,1)
         ones(n,1)];

    D = sparse(rr,cc,vv,ny+1,nx+1);

    A = cumsum(cumsum(full(D),1),2);

    mask = A(1:ny,1:nx)>0;

end

% =========================================================
% LOCAL FUNCTION - RECTANGLE OVERLAP
% =========================================================

function area = overlapArea(a,b)

    x1 = max(a(1),b(1));
    x2 = min(a(1)+a(3),b(1)+b(3));

    y1 = max(a(2),b(2));
    y2 = min(a(2)+a(4),b(2)+b(4));

    area = max(0,x2-x1)*max(0,y2-y1);

end
