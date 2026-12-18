%% =========================================================
% FIGURE 6: TRACKED AND REGIONAL RIDGE EVOLUTION
%
% (a) FYI sail width evolution
% (b) FYI sail width-to-height ratio evolution
% (c) Regional vs tracked FYI width-height geometry
% (d) Regional ridge density
% (e) FYI absolute widening vs initial sail height
% (f) FYI interval-averaged W/H change rate by height
%
% Tracked data:
%   A10 orientation-corrected sail widths
%
% Regional data:
%   A14 full-scan minimum-width statistics
%
% Regional height groups use CURRENT sail height.
% Tracked height groups use INITIAL sail height.
%
% Ridge density:
%   FYI and SYI components share the same total
%   valid sampled transect length.
%
% One PNG output.
% MATLAB R2024a.
% =========================================================
clear; close all

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.08622;
sty.height       = 9.481;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Arial';
sty.tick         = 9;
sty.label        = 10;
sty.title        = 10;
sty.legend       = 9;
sty.panel        = 10;
sty.sharedLegend = 10;
sty.annotation   = 9;

% =========================================================
% 1. PATHS
% =========================================================
tracked_dir = ...
    fileparts(fileparts(mfilename('fullpath')));
regional_dir = ...
    fullfile(fileparts(fileparts(mfilename('fullpath'))),'processed','regional');
tracked_file = fullfile(tracked_dir, ...
    'processed','ridge_width_corrected.mat');
regional_file = fullfile(regional_dir, ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');
output_png = fullfile(tracked_dir, ...
    'figures','Fig6_regional.png');
assert(isfile(tracked_file), ...
    'Tracked MAT file missing.');
assert(isfile(regional_file), ...
    'Regional MAT file missing.');
% =========================================================
% 2. SETTINGS
% =========================================================
height_cut = 1.0;
blue   = [0.25 0.51 0.73];
orange = [0.84 0.42 0.17];
green  = [0.31 0.64 0.45];
gray_color = [0.50 0.50 0.50];
dark   = [0.18 0.18 0.18];
date_start = datetime(2019,10,1);
date_end = datetime(2020,5,17);
month_ticks = datetime(2019,10,1): ...
    calmonths(1):datetime(2020,5,1);
% Width-height distribution limits
geo_width_max = 25;
geo_height_max = 3.5;
width_edges = 0:0.5:geo_width_max;
height_edges = 0:0.10:geo_height_max;
width_centers = ...
    (width_edges(1:end-1)+width_edges(2:end))/2;
height_centers = ...
    (height_edges(1:end-1)+height_edges(2:end))/2;
% Smoothing affects only the regional density display.
% It does not affect any statistical calculations.
density_smoothing_sigma = 1.0;
% =========================================================
% 3. LOAD TRACKED DATA
% =========================================================
A = load(tracked_file,'CorrectedObservations');
assert(isfield(A,'CorrectedObservations'));
T = A.CorrectedObservations;
clear A
required_T = { ...
    'RidgeID','ScanIndex','DateNum', ...
    'W_min_m','WH_min'};
assert(all(ismember(required_T, ...
    T.Properties.VariableNames)), ...
    'Missing tracked variables.');
RID = string(T.RidgeID);
scanT = double(T.ScanIndex);
W = double(T.W_min_m);
WH = double(T.WH_min);
H = W./WH;
if isdatetime(T.DateNum)
    datesT = T.DateNum;
else
    datesT = datetime(double(T.DateNum), ...
        'ConvertFrom','datenum');
end
datesT = dateshift(datesT,'start','day');
validT = ...
    isfinite(W) & W>0 & ...
    isfinite(WH) & WH>0 & ...
    isfinite(H) & H>0 & ...
    ~isnat(datesT);
if ismember('QCpass',T.Properties.VariableNames)
    validT = validT & logical(T.QCpass);
end
fprintf('Valid observations: %d/%d\n', ...
    nnz(validT),height(T));
ids = unique(RID(validT),'stable');
% =========================================================
% 4. INITIAL AND FINAL RIDGE GEOMETRY
% =========================================================
RidgeID = strings(0,1);
IceType = strings(0,1);
H0 = [];
W0 = [];
Wlast = [];
DeltaW = [];
DeltaWH = [];
Duration = [];
for r = 1:numel(ids)
    idx = find(RID==ids(r) & validT);
    [~,ord] = sort(datesT(idx));
    idx = idx(ord);
    if numel(idx)<2
        continue
    end
    i0 = idx(1);
    i1 = idx(end);
    dt = days(datesT(i1)-datesT(i0));
    if ~isfinite(dt) || dt<=0
        continue
    end
    ice = "";
    if ismember('IceType',T.Properties.VariableNames)
        label = upper(strtrim(string(T.IceType(i0))));
        if label=="FYI" || label=="SYI"
            ice = label;
        end
    end
    if strlength(ice)==0
        if scanT(i0)==1
            ice = "SYI";
        else
            ice = "FYI";
        end
    end
    RidgeID(end+1,1) = ids(r);
    IceType(end+1,1) = ice;
    H0(end+1,1) = H(i0);
    W0(end+1,1) = W(i0);
    Wlast(end+1,1) = W(i1);
    DeltaW(end+1,1) = W(i1)-W(i0);
    DeltaWH(end+1,1) = WH(i1)-WH(i0);
    Duration(end+1,1) = dt;
end
R = table( ...
    RidgeID,IceType,H0,W0,Wlast,DeltaW,Duration,DeltaWH);
R.Group = zeros(height(R),1);
R.Group(R.IceType=="FYI" & ...
    R.H0<height_cut) = 1;
R.Group(R.IceType=="FYI" & ...
    R.H0>=height_cut) = 2;
R.Group(R.IceType=="SYI") = 3;
assert(all(R.Group>=1 & R.Group<=3));
assert(height(R)==43, ...
    'Expected 43 tracked ridges.');
fprintf('\nTracked ridges: %d\n',height(R));
fprintf('FYI <1 m: %d\n',nnz(R.Group==1));
fprintf('FYI >=1 m: %d\n',nnz(R.Group==2));
fprintf('SYI: %d\n',nnz(R.Group==3));
% =========================================================
% 5. ASSIGN TYPE AND GROUP TO TRACKED OBSERVATIONS
% =========================================================
iceObs = strings(height(T),1);
groupObs = zeros(height(T),1);
for r = 1:height(R)
    q = RID==R.RidgeID(r);
    iceObs(q) = R.IceType(r);
    groupObs(q) = R.Group(r);
end
fyiObs = validT & iceObs=="FYI";
% =========================================================
% 6. TRACKED FYI WIDTH AND W/H EVOLUTION
% =========================================================
tracked_dates = sort(unique(datesT(validT)));
nt = numel(tracked_dates);
tracked_W = nan(nt,2);
tracked_WH = nan(nt,2);
tracked_N = zeros(nt,2);
for i = 1:nt
    for g = 1:2
        members = R.RidgeID(R.Group==g);
        widths = [];
        ratios = [];
        for rr = 1:numel(members)
            q = validT & ...
                RID==members(rr) & ...
                datesT==tracked_dates(i);
            if ~any(q)
                continue
            end
            widths(end+1,1) = mean(W(q));
            ratios(end+1,1) = mean(WH(q));
        end
        tracked_N(i,g) = numel(widths);
        if ~isempty(widths)
            tracked_W(i,g) = mean(widths);
            tracked_WH(i,g) = mean(ratios);
        end
    end
end
% =========================================================
% 7. RIDGE-BALANCED TRACKED FYI WEIGHTS
% =========================================================
fyi_ids = R.RidgeID(R.IceType=="FYI");
nFYI = numel(fyi_ids);
wTrack = zeros(height(T),1);
for r = 1:nFYI
    q = fyiObs & RID==fyi_ids(r);
    assert(any(q));
    wTrack(q) = 1/(nFYI*nnz(q));
end
assert(abs(sum(wTrack)-1)<1e-10);
% Fraction of tracked FYI observations below 1 m
% using equal total weight per ridge
tracked_small_pct = ...
    100*sum(wTrack(fyiObs & H<height_cut));
% =========================================================
% 8. LOAD REGIONAL DATA
% =========================================================
A = load(regional_file, ...
    'RegionalSummary','CorrectedCrossings');
S = A.RegionalSummary;
C = A.CorrectedCrossings;
clear A
required_C = { ...
    'ScanIndex','IceType','Height_m', ...
    'QCPass','WidthMin_m','WHMin'};
required_S = { ...
    'Date','ScanIndex','IceType', ...
    'NQC','ValidTransect_km'};
assert(all(ismember(required_C, ...
    C.Properties.VariableNames)), ...
    'Missing regional crossing variables.');
assert(all(ismember(required_S, ...
    S.Properties.VariableNames)), ...
    'Missing regional summary variables.');
summary_dates = dateshift(S.Date,'start','day');
scan_dates = sort(unique(summary_dates));
nd = numel(scan_dates);
assert(nd==15, ...
    'Expected 15 regional ALS surveys.');
assert(scan_dates(1)==datetime(2019,10,2));
assert(scan_dates(end)==datetime(2020,5,10));
scanR = double(C.ScanIndex);
iceR = string(C.IceType);
HR = double(C.Height_m);
WR = double(C.WidthMin_m);
QR = double(C.WHMin);
qcR = logical(C.QCPass);
fprintf('Regional records: %d\n',height(C));
clear C
% =========================================================
% 9. DATE WEIGHTS
%
% Match regional geometric distribution to
% the observation dates of tracked FYI ridges.
% =========================================================
dateWeight = zeros(nd,1);
for i = 1:nd
    q = fyiObs & datesT==scan_dates(i);
    dateWeight(i) = sum(wTrack(q));
end
assert(abs(sum(dateWeight)-1)<1e-8, ...
    'Tracked FYI dates do not match regional surveys.');
% =========================================================
% 10. REGIONAL GEOMETRY AND RIDGE COUNTS
% =========================================================
regional_W = nan(nd,2);
regional_WH = nan(nd,2);
% Group 1: FYI <1 m
% Group 2: FYI >=1 m
% Group 3: SYI
regional_N = zeros(nd,3);
% Columns: FYI and SYI valid transect lengths
regional_length = nan(nd,2);
% Regional width-height joint probability
% Rows = height bins, columns = width bins
regional_joint = zeros( ...
    numel(height_centers), ...
    numel(width_centers));
regional_joint_coverage = zeros(nd,1);
regional_small_fraction = zeros(nd,1);
for i = 1:nd
    for ice_idx = 1:2
        if ice_idx==1
            ice = "FYI";
        else
            ice = "SYI";
        end
        row = S( ...
            summary_dates==scan_dates(i) & ...
            string(S.IceType)==ice,:);
        assert(height(row)==1, ...
            'Missing regional summary row.');
        ix = find( ...
            scanR==double(row.ScanIndex) & ...
            iceR==ice & qcR);
        expected_N = double(row.NQC);
        assert(numel(ix)==expected_N, ...
            'Regional QC count mismatch.');
        L = double(row.ValidTransect_km);
        assert(isfinite(L) && L>0, ...
            'Invalid valid sampled length.');
        regional_length(i,ice_idx) = L;
        hh = HR(ix);
        ww = WR(ix);
        qq = QR(ix);
        assert(all(isfinite(hh)) && ...
            all(isfinite(ww) & ww>0), ...
            'Invalid regional geometry.');
        if ice_idx==1
            % -------------------------------------------------
            % FYI WIDTH AND W/H BY CURRENT HEIGHT
            % -------------------------------------------------
            small = hh<height_cut;
            large = hh>=height_cut;
            regional_N(i,1) = nnz(small);
            regional_N(i,2) = nnz(large);
            regional_W(i,1) = mean(ww(small));
            regional_W(i,2) = mean(ww(large));
            q1 = qq(small);
            q2 = qq(large);
            q1 = q1(isfinite(q1) & q1>0);
            q2 = q2(isfinite(q2) & q2>0);
            regional_WH(i,1) = mean(q1);
            regional_WH(i,2) = mean(q2);
            assert(sum(regional_N(i,1:2))==expected_N);
            regional_small_fraction(i) = mean(small);
            % -------------------------------------------------
            % DATE-MATCHED REGIONAL WIDTH-HEIGHT DISTRIBUTION
            % -------------------------------------------------
            if dateWeight(i)>0
                joint_counts = histcounts2( ...
                    hh,ww,height_edges,width_edges);
                regional_joint = regional_joint + ...
                    dateWeight(i)* ...
                    joint_counts/numel(hh);
                regional_joint_coverage(i) = ...
                    sum(joint_counts(:))/numel(hh);
            end
        else
            regional_N(i,3) = numel(ww);
            assert(regional_N(i,3)==expected_N);
        end
    end
end
assert(all(isfinite(regional_W(:))));
assert(all(isfinite(regional_WH(:))));
regional_coverage = sum( ...
    dateWeight.*regional_joint_coverage);
tracked_geo = fyiObs & ...
    W<=geo_width_max & H<=geo_height_max;
tracked_coverage = sum(wTrack(tracked_geo));
regional_small_pct = ...
    100*sum(dateWeight.*regional_small_fraction);
% =========================================================
% 11. PREPARE REGIONAL DENSITY CONTOURS
%
% Smooth regional joint distribution for plotting only.
%
% The probability contours represent 50% and 90%
% of the regional joint probability mass inside
% the displayed width-height domain.
%
% Raw regional_joint remains unchanged.
% =========================================================
Praw = regional_joint;
assert(sum(Praw(:))>0, ...
    'Empty regional width-height distribution.');
% Small Gaussian kernel, constructed without
% requiring the Image Processing Toolbox.
[xk,yk] = meshgrid(-3:3,-3:3);
kernel = exp( ...
    -(xk.^2+yk.^2)/ ...
    (2*density_smoothing_sigma^2));
kernel = kernel/sum(kernel(:));
Pdisplay = conv2(Praw,kernel,'same');
% Normalize only for display and contour thresholds.
Pdisplay = Pdisplay/sum(Pdisplay(:));
% Determine probability-density thresholds enclosing
% 50% and 90% of the displayed regional distribution.
values = sort(Pdisplay(:),'descend');
cumulative = cumsum(values);
idx50 = find(cumulative>=0.50,1,'first');
idx90 = find(cumulative>=0.90,1,'first');
level50 = values(idx50);
level90 = values(idx90);
assert(level50>level90, ...
    'Contour levels are not distinct.');
% Moderate gamma correction reveals regional variation
% away from the highest-density bin. Display only.
% Smaller gamma makes intermediate density more visible.
% =========================================================
% REGIONAL DENSITY VISUALIZATION
% Display-only contrast and low-density suppression
% =========================================================

regional_gamma = 0.45;
regional_cutoff = 0.000;  % X% of maximum smoothed density

Pnorm = Pdisplay ./ max(Pdisplay(:));

% Remove the display of very low-density areas,
% retaining the underlying statistical distribution.
Pvisual = max(0, ...
    (Pnorm - regional_cutoff) / (1 - regional_cutoff));
% Fraction of smoothed regional probability mass
% suppressed from the grayscale display

suppressed_mass = 100 * ...
    sum(Pdisplay(Pnorm < regional_cutoff),'all') ...
    / sum(Pdisplay,'all');

fprintf('Regional density cutoff: %.1f%% of maximum\n', ...
    100*regional_cutoff);

fprintf('Regional probability mass below cutoff: %.2f%%\n', ...
    suppressed_mass);

% Nonlinear contrast enhancement
density_image = Pvisual.^regional_gamma;
% White-to-light/mid-grey colormap (no near-black peak).
% Regional field remains opaque, so it will not wash out.
g = linspace(1.0,0.55,256)';
gray_map = [g g g];
% =========================================================
% 12. REGIONAL RIDGE DENSITY
%
% Corrected common denominator.
%
% All three ridge classes use:
%
% L_total = L_FYI + L_SYI
%
% Requires complementary nonoverlapping FYI/SYI
% sampling masks.
% =========================================================
L_total = sum(regional_length,2);
assert(all(isfinite(L_total) & L_total>0));
ridge_density = regional_N./L_total;
density_total = sum(ridge_density,2);
density_check = sum(regional_N,2)./L_total;
assert(all(abs(density_total-density_check)<1e-10));
% =========================================================
% 13. FYI WIDENING STATISTICS
% =========================================================
isFYI = R.IceType=="FYI";
% Dimensionless W/H change per 100 observed days
WH_change_rate = 100*R.DeltaWH./R.Duration;

% Initial height vs absolute widening
[rhoFYI,pFYI] = corr( ...
    R.H0(isFYI),R.DeltaW(isFYI), ...
    'Type','Spearman', ...
    'Rows','complete');

% Initial height vs W/H change rate
[rhoWHrate,pWHrate] = corr( ...
    R.H0(isFYI),WH_change_rate(isFYI), ...
    'Type','Spearman', ...
    'Rows','complete');
% Three initial FYI height classes
rate_edges = [0.6 1.0 1.5 Inf];
rate_labels = { ...
    '0.6-1.0 m', ...
    '1.0-1.5 m', ...
    '\geq 1.5 m'};
rate_colors = [blue;orange;green];
class_rate = cell(3,1);
class_N = zeros(3,1);
for g = 1:3
    q = isFYI & ...
        R.H0>=rate_edges(g) & ...
        R.H0<rate_edges(g+1);
    class_rate{g} = WH_change_rate(q);
    class_N(g) = nnz(q);
end
assert(sum(class_N)==nnz(isFYI));
% =========================================================
% 14. CONSOLE OUTPUT
% =========================================================
fprintf('\nFYI CURRENT SAIL HEIGHT <1 M\n');
fprintf('Regional: %.1f%%\n',regional_small_pct);
fprintf('Tracked:  %.1f%%\n',tracked_small_pct);
fprintf('\nWIDTH-HEIGHT PLOT COVERAGE\n');
fprintf('Regional: %.1f%%\n',100*regional_coverage);
fprintf('Tracked:  %.1f%%\n',100*tracked_coverage);
fprintf('\nFYI HEIGHT VS ABSOLUTE WIDENING\n');
fprintf('Spearman rho: %.3f\n',rhoFYI);
fprintf('p: %.5f\n',pFYI);
fprintf('\nFYI HEIGHT VS W/H CHANGE RATE\n');
fprintf('Spearman rho: %+.3f\n',rhoWHrate);
fprintf('p: %.5f\n',pWHrate);
fprintf('\nFYI INTERVAL-AVERAGED W/H CHANGE RATE (per 100 days)\n');
fprintf('%-13s %5s %10s %10s %10s\n', ...
    'Class','N','Median','P25','P75');
for g = 1:3
    v = class_rate{g};
    fprintf('%-13s %5d %10.2f %10.2f %10.2f\n', ...
        rate_labels{g}, ...
        class_N(g), ...
        median(v), ...
        prctile(v,25), ...
        prctile(v,75));
end
fprintf('\nREGIONAL RIDGE DENSITY (km^-1)\n');
fprintf('%-12s %9s %9s %9s %9s\n', ...
    'Date','FYI<1','FYI>=1','SYI','Total');
for i = 1:nd
    fprintf('%-12s %9.2f %9.2f %9.2f %9.2f\n', ...
        datestr(scan_dates(i),'yyyy-mm-dd'), ...
        ridge_density(i,1), ...
        ridge_density(i,2), ...
        ridge_density(i,3), ...
        density_total(i));
end
% =========================================================
% FIGURE 6 CONSISTENCY CHECKS
% =========================================================
fprintf('\nFIGURE 5 - FINAL NUMERICAL CHECKS\n');
for ice = ["FYI", "SYI"]
    q = R.IceType == ice;

    fprintf('%s: mean widening = %.2f m, mean duration = %.1f days (N=%d)\n', ...
        ice, mean(R.DeltaW(q)), mean(R.Duration(q)), nnz(q));
end
fprintf('\nRegional FYI sail widths:\n');
fprintf('H < 1 m:  October %.2f m -> May %.2f m\n', ...
    regional_W(1,1), regional_W(end,1));
fprintf('H >= 1 m: October %.2f m -> May %.2f m\n', ...
    regional_W(1,2), regional_W(end,2));
% =========================================================
% 15. FIGURE
% =========================================================
fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl = tiledlayout(fig,3,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');
ax1 = nexttile(tl,1);
ax2 = nexttile(tl,2);
ax3 = nexttile(tl,3);
ax4 = nexttile(tl,4);
ax5 = nexttile(tl,5);
ax6 = nexttile(tl,6);
% =========================================================
% PANEL A - FYI SAIL WIDTH
% =========================================================
hold(ax1,'on');
a1 = plot(ax1,scan_dates,regional_W(:,1), ...
    '--o', ...
    'Color',blue, ...
    'MarkerFaceColor','w', ...
    'LineWidth',1.5, ...
    'MarkerSize',3.5);
a2 = plot(ax1,scan_dates,regional_W(:,2), ...
    '--o', ...
    'Color',orange, ...
    'MarkerFaceColor','w', ...
    'LineWidth',1.5, ...
    'MarkerSize',3.5);
a3 = plot(ax1,tracked_dates,tracked_W(:,1), ...
    'o', ...
    'LineStyle','none', ...
    'Color',blue, ...
    'MarkerFaceColor',blue, ...
    'MarkerSize',4.5);
a4 = plot(ax1,tracked_dates,tracked_W(:,2), ...
    'o', ...
    'LineStyle','none', ...
    'Color',orange, ...
    'MarkerFaceColor',orange, ...
    'MarkerSize',4.5);
title(ax1,'FYI sail width', ...
    'FontWeight','normal');
ylabel(ax1,'Mean sail width (m)');
set_calendar_axis(ax1, ...
    date_start,date_end,month_ticks);
set_y_limits(ax1,[regional_W(:);tracked_W(:)]);
% =========================================================
% PANEL B - FYI WIDTH-TO-HEIGHT RATIO
% =========================================================
hold(ax2,'on');
plot(ax2,scan_dates,regional_WH(:,1), ...
    '--o', ...
    'Color',blue, ...
    'MarkerFaceColor','w', ...
    'LineWidth',1.5, ...
    'MarkerSize',3.5);
plot(ax2,scan_dates,regional_WH(:,2), ...
    '--o', ...
    'Color',orange, ...
    'MarkerFaceColor','w', ...
    'LineWidth',1.5, ...
    'MarkerSize',3.5);
plot(ax2,tracked_dates,tracked_WH(:,1), ...
    'o', ...
    'LineStyle','none', ...
    'Color',blue, ...
    'MarkerFaceColor',blue, ...
    'MarkerSize',4.5);
plot(ax2,tracked_dates,tracked_WH(:,2), ...
    'o', ...
    'LineStyle','none', ...
    'Color',orange, ...
    'MarkerFaceColor',orange, ...
    'MarkerSize',4.5);
title(ax2,'FYI sail width-to-height ratio', ...
    'FontWeight','normal');
ylabel(ax2,'Mean W/H');
set_calendar_axis(ax2, ...
    date_start,date_end,month_ticks);
set_y_limits(ax2,[regional_WH(:);tracked_WH(:)]);
% =========================================================
% PANEL C - WIDTH-HEIGHT DISTRIBUTIONS
%
% Grey background: date-matched regional FYI density.
% Lines: 50% and 90% probability contours.
% Smaller translucent points: tracked FYI observations.
% Dotted lines: constant W/H.
% =========================================================
hold(ax3,'on');
% Regional density image
im = imagesc(ax3, ...
    width_centers, ...
    height_centers, ...
    density_image);
ax3.YDir = 'normal';
colormap(ax3,gray_map);
clim(ax3,[0 1]);
% Keep the regional image opaque to preserve readable greys.
im.AlphaData = ones(size(Pdisplay));
% Regional probability contours
%
% 90% contour: lighter dashed line
% 50% contour: darker solid line
[~,h90] = contour(ax3, ...
    width_centers,height_centers,Pdisplay, ...
    [level90 level90], ...
    '--', ...
    'LineColor',[0.54 0.54 0.54], ...
    'LineWidth',0.85);

[~,h50] = contour(ax3, ...
    width_centers,height_centers,Pdisplay, ...
    [level50 level50], ...
    '-', ...
    'LineColor',[0.38 0.38 0.38], ...
    'LineWidth',1.0);
% Constant W/H reference lines
%
% H = W / (W/H)
xx = linspace(0,geo_width_max,300);

for ratio = [4 8 12]

    plot(ax3,xx,xx/ratio, ...
        ':', ...
        'Color',[0.52 0.52 0.52], ...
        'LineWidth',0.8, ...
        'HandleVisibility','off');

end
% Label ratio lines
ratio_values = [4 8 12];
label_x = [9.0 21.5 23.5];

for k = 1:numel(ratio_values)

    ratio = ratio_values(k);
    xpos = label_x(k);
    ypos = xpos/ratio + 0.09;

    text(ax3,xpos,ypos, ...
        sprintf('W/H = %d',ratio), ...
        'FontSize',sty.annotation, ...
        'Color',[0.36 0.36 0.36], ...
        'BackgroundColor','w', ...
        'Margin',0.5, ...
        'HorizontalAlignment','right');

end
% Tracked FYI observations
qSmall = fyiObs & groupObs==1;
qLarge = fyiObs & groupObs==2;
p1 = scatter(ax3, ...
    W(qSmall),H(qSmall), ...
    12,blue,'filled', ...
    'MarkerFaceAlpha',0.48, ...
    'MarkerEdgeColor','none');
p2 = scatter(ax3, ...
    W(qLarge),H(qLarge), ...
    12,orange,'filled', ...
    'MarkerFaceAlpha',0.48, ...
    'MarkerEdgeColor','none');
title(ax3,'FYI sail geometry and representativeness', ...
    'FontWeight','normal');
xlabel(ax3,'Sail width (m)');
ylabel(ax3,'Sail height (m)');
xlim(ax3,[0 geo_width_max]);
ylim(ax3,[0 geo_height_max]);
% Geometric representativeness annotation
annotation_text = sprintf( ...
    'H < 1 m: %.0f%% regional, %.0f%% tracked', ...
    regional_small_pct,tracked_small_pct);
text(ax3,0.98,0.96, ...
    annotation_text, ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','top', ...
    'FontSize',sty.annotation, ...
    'Color',dark, ...
    'BackgroundColor','w', ...
    'Margin',2);
legend(ax3,[h50 h90 p1 p2], ...
    {'Regional 50%', ...
     'Regional 90%', ...
     'Tracked <1 m', ...
     'Tracked \geq 1 m'}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',sty.legend);
% =========================================================
% PANEL D - REGIONAL RIDGE DENSITY
% =========================================================
hold(ax4,'on');
d = area(ax4,scan_dates,ridge_density);
d(1).FaceColor = blue;
d(2).FaceColor = orange;
d(3).FaceColor = gray_color;
for j = 1:3
    d(j).FaceAlpha = 0.76;
    d(j).LineWidth = 0.7;
end
dtotal = plot(ax4, ...
    scan_dates,density_total, ...
    '-', ...
    'Color',dark, ...
    'LineWidth',1.1);
title(ax4,'Regional ridge density', ...
    'FontWeight','normal');
ylabel(ax4,'Ridge density (km^{-1})');
set_calendar_axis(ax4, ...
    date_start,date_end,month_ticks);
ylim(ax4,[0 max(density_total)*1.12]);
legend(ax4,[d(:)' dtotal], ...
    {'FYI <1 m','FYI \geq 1 m','SYI','Total'}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',sty.legend);
% =========================================================
% PANEL E - FYI ABSOLUTE WIDENING
% =========================================================
hold(ax5,'on');
q1 = R.Group==1;
q2 = R.Group==2;
s1 = scatter(ax5, ...
    R.H0(q1),R.DeltaW(q1), ...
    38,blue,'filled', ...
    'MarkerEdgeColor','w', ...
    'LineWidth',0.5);
s2 = scatter(ax5, ...
    R.H0(q2),R.DeltaW(q2), ...
    38,orange,'filled', ...
    'MarkerEdgeColor','w', ...
    'LineWidth',0.5);
% Ordinary least-squares visual fit
coef = polyfit( ...
    R.H0(isFYI),R.DeltaW(isFYI),1);
xfit = linspace( ...
    min(R.H0(isFYI)), ...
    max(R.H0(isFYI)),100);
plot(ax5,xfit,polyval(coef,xfit), ...
    '--', ...
    'Color',dark, ...
    'LineWidth',1.2, ...
    'HandleVisibility','off');
yline(ax5,0,':', ...
    'Color',gray_color, ...
    'HandleVisibility','off');
title(ax5,'FYI sail widening', ...
    'FontWeight','normal');
xlabel(ax5,'Initial sail height (m)');
ylabel(ax5,'Absolute widening (m)');
xlim(ax5,[ ...
    max(0,min(R.H0(isFYI))-0.12), ...
    max(R.H0(isFYI))+0.12]);
set_y_limits(ax5,[R.DeltaW(isFYI);0]);
legend(ax5,[s1 s2], ...
    {sprintf('H_0 <1 m (n=%d)',nnz(q1)), ...
     sprintf('H_0 \\geq 1 m (n=%d)',nnz(q2))}, ...
    'Location','northwest', ...
    'Box','off', ...
    'FontSize',sty.legend);
if pFYI<0.001
    rho_label = sprintf( ...
        '\\rho = %.2f, p < 0.001',rhoFYI);
else
    rho_label = sprintf( ...
        '\\rho = %.2f, p = %.3f',rhoFYI,pFYI);
end
% =========================================================
% PANEL F - FYI INTERVAL-AVERAGED W/H CHANGE RATE
%
% Individual values, class medians, and IQRs.
% =========================================================
hold(ax6,'on');
median_handle = gobjects(1);
for g = 1:3
    v = class_rate{g};
    n = numel(v);
    if n==0
        continue
    end
    % Deterministic spreading to reveal overlaps
    jitter = linspace(-0.17,0.17,n)';
    scatter(ax6, ...
        g+jitter,v, ...
        33,rate_colors(g,:), ...
        'filled', ...
        'MarkerEdgeColor','w', ...
        'LineWidth',0.45, ...
        'HandleVisibility','off');
    med = median(v);
    p25 = prctile(v,25);
    p75 = prctile(v,75);
    % Thick IQR bar
    plot(ax6,[g g],[p25 p75], ...
        '-', ...
        'Color',dark, ...
        'LineWidth',3.1, ...
        'HandleVisibility','off');
    % Short horizontal caps
    plot(ax6,[g-0.055 g+0.055], ...
        [p25 p25], ...
        '-', ...
        'Color',dark, ...
        'LineWidth',1.5, ...
        'HandleVisibility','off');
    plot(ax6,[g-0.055 g+0.055], ...
        [p75 p75], ...
        '-', ...
        'Color',dark, ...
        'LineWidth',1.5, ...
        'HandleVisibility','off');
    % Large median diamond
    hm = scatter(ax6, ...
        g,med,95,'d', ...
        'MarkerEdgeColor',dark, ...
        'MarkerFaceColor','w', ...
        'LineWidth',1.6);
    if g==1
        median_handle = hm;
    else
        hm.HandleVisibility = 'off';
    end
end
yline(ax6,0,':', ...
    'Color',gray_color, ...
    'HandleVisibility','off');
title(ax6,'FYI W/H change rate', ...
    'FontWeight','normal');
ylabel(ax6,'Change in W/H per 100 days');
xlim(ax6,[0.5 3.5]);
xticks(ax6,1:3);
% Add sample sizes directly to x-axis labels
class_tick_labels = cell(3,1);
for g = 1:3
    class_tick_labels{g} = sprintf( ...
        '%s (n=%d)',rate_labels{g},class_N(g));
end
xticklabels(ax6,class_tick_labels);
xlabel(ax6,'Initial sail height (m)');

all_rates = WH_change_rate(isFYI);
set_y_limits(ax6,[all_rates;0]);
% ---------------------------------------------------------
% Spearman correlation: initial height vs W/H change rate
% ---------------------------------------------------------
if pWHrate < 0.001
    rate_label = sprintf( ...
        '\\rho = %.2f, p < 0.001',rhoWHrate);
else
    rate_label = sprintf( ...
        '\\rho = %.2f, p = %.3f',rhoWHrate,pWHrate);
end
% =========================================================
% 16. COMMON FORMATTING
% =========================================================
for ax = [ax1 ax2 ax3 ax4 ax5 ax6]
    grid(ax,'off');
    box(ax,'on');
    set(ax, ...
        'FontName',sty.fontName, ...
        'FontSize',sty.tick, ...
        'TickDir','in', ...
        'TickLength',[0.012 0.012], ...
        'LineWidth',0.8, ...
        'Layer','top');

    ax.XLabel.FontSize = sty.label;
    ax.YLabel.FontSize = sty.label;
    ax.Title.FontSize = sty.title;
end
% =========================================================
% 17. SHARED LEGEND FOR PANELS A AND B
% =========================================================
lgd = legend(ax1,[a1 a2 a3 a4], ...
    {'Regional <1 m', ...
     'Regional \geq 1 m', ...
     'Tracked <1 m', ...
     'Tracked \geq 1 m'}, ...
    'Orientation','horizontal', ...
    'NumColumns',4, ...
    'Box','off', ...
    'FontSize',sty.sharedLegend);
lgd.Layout.Tile = 'north';
% =========================================================
% 18. PANEL LETTERS
% =========================================================
drawnow;
axes_all = [ax1 ax2 ax3 ax4 ax5 ax6];
letters = {'(a)','(b)','(c)','(d)','(e)','(f)'};
for i = 1:6
    text(axes_all(i), ...
        -0.095,1.025,letters{i}, ...
        'Units','normalized', ...
        'FontSize',sty.panel, ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'Clipping','off');
end
% =========================================================
% 19. SAVE
% =========================================================
exportgraphics(fig,output_png,'Resolution',sty.dpi);
fprintf('\n====================================================\n');
fprintf('A47 - UPDATED FIGURE 5 COMPLETED\n');
fprintf('====================================================\n');
fprintf('Figure saved:\n%s\n',output_png);
% =========================================================
% LOCAL FUNCTIONS
% =========================================================
function set_calendar_axis(ax,d0,d1,ticks)
    ax.XLim = [d0 d1];
    ax.XTick = ticks;
    ax.XTickLabel = ...
        cellstr(datestr(ticks,'mmm'));
end
function set_y_limits(ax,values)
    values = values(isfinite(values));
    if isempty(values)
        return
    end
    lo = min(values);
    hi = max(values);
    if hi<=lo
        hi = lo+0.2;
    end
    margin = max(0.05,0.08*(hi-lo));
    ylim(ax,[lo-margin hi+margin]);
end
