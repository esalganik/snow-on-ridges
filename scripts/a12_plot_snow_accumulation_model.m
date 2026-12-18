
% =========================================================
% A12 - FIGURE 5: TRACKED-RIDGE SNOW ACCUMULATION
%
% Four-panel analysis of tracked-ridge snow accumulation:
%
% (a) Spatial snow anomaly
% (b) Seasonal snow accumulation evolution
% (c) Snow accumulation since ridge reference scan
% (d) Sail width versus height, colored by snow
%
% Panel (a) uses crest-centred profiles and a ridge-level bootstrap.
% Uses reproduced A11 results for (b-d); no model refitting.
%
% INPUT:
%   processed/snow_model_results.mat
%   processed/ridge_width_corrected.mat
%   processed/ridge_statistics/R*_statistics.mat
%
% OUTPUT:
%   figures/Fig5_43_ridges.png
%
% =========================================================

clear; close all;


% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.11449;
sty.height       = 8.105;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 9;
sty.label        = 10;
sty.title        = 10;
sty.legend       = 9;
sty.panel        = 10;
sty.annotation   = 9;
sty.colorbar     = 9;

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','snow_model_results.mat');

figureDir = fullfile(projectDir,'figures');

outputFile = fullfile( ...
    figureDir,'Fig5_43_ridges.png');

assert(isfile(inputFile), ...
    'A11 output missing: %s',inputFile);

if ~isfolder(figureDir)
    mkdir(figureDir);
end

% =========================================================
% FIGURE SETTINGS
% =========================================================

dateStart = datetime(2019,9,1);
dateEnd = datetime(2020,5,15);

observedColor = [0.05 0.05 0.05];
predictedColor = [0.20 0.50 0.75];

% Load the original Managua colormap when available
% within the reproducibility project.
% Otherwise use a documented built-in fallback.

cmapFile = fullfile( ...
    projectDir,'inputs','managua.mat');

if isfile(cmapFile)

    C = load(cmapFile);

    if isfield(C,'managua100')
        cmap = C.managua100;
    elseif isfield(C,'managua')
        cmap = C.managua;
    else
        error('Managua colormap variable missing.');
    end

else

    warning(['Managua colormap missing from inputs. ' ...
        'Using parula; colors will differ from original.']);

    cmap = parula(100);

end

assert(size(cmap,2)==3, ...
    'Colormap must be an N x 3 matrix.');

% =========================================================
% LOAD REPRODUCED MODEL RESULTS
% =========================================================

S = load(inputFile, ...
    'Predictions', ...
    'ModelStatistics', ...
    'ModelResults', ...
    'DateSummary', ...
    'AgeSummary');

required = { ...
    'Predictions', ...
    'ModelStatistics', ...
    'ModelResults', ...
    'DateSummary', ...
    'AgeSummary'};

assert(all(isfield(S,required)), ...
    'A11 output is incomplete.');

T = S.Predictions;
D = S.DateSummary;
A = S.AgeSummary;
M = S.ModelResults;

% =========================================================
% EXTRACT OBSERVATIONS
% =========================================================

dateNum = double(T.DateNum(:));

age = double(T.AgeDays(:));

snow = double(T.Snow30_cm(:));

W = double(T.W_min_m(:));

H = double(T.H_A35_m(:));

WH = double(T.WH_min(:));

ridge = double(T.RidgeID(:));

% LORO predictions already calculated by A11.

snowPred = double(T.Pred_TimeWH_cm(:));

assert(all(isfinite( ...
    [dateNum age snow W H WH snowPred]),'all'), ...
    'Nonfinite observations or model predictions.');

nR = numel(unique(ridge));
n = height(T);

assert(n==M.Nobservations && nR==M.Nridges, ...
    'A11 dataset and model summary disagree.');

% =========================================================
% REPRODUCED RIDGE-BALANCED SUMMARIES
% =========================================================

dates = datenum(D.Date);

meanDate = D.ObservedSnow_cm(:);

predDate = D.PredictedSnow_cm(:);

ageCenters = A.AgeDays(:);

meanAge = A.ObservedSnow_cm(:);

predAge = A.PredictedSnow_cm(:);

CVR2 = M.CVR2(:);

assert(numel(CVR2)>=3, ...
    'A11 must contain three model CV R2 values.');

% =========================================================
% COLOR LIMITS
% =========================================================

WHlimits = prctile(WH,[2 98]);

snowColorLimits = prctile(snow,[2 98]);

% =========================================================
% FIGURE
% =========================================================

fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');

ax0 = axes('Parent',fig);
plotSpatialAnomaly(ax0,projectDir,sty);

ax1 = axes('Parent',fig);
ax2 = axes('Parent',fig);
ax3 = axes('Parent',fig);

% annotation(fig,'textbox', ...
%     [0.25 0.965 0.50 0.028], ...
%     'String',sprintf( ...
%     '%d tracked ridges | %d observations',nR,n), ...
%     'EdgeColor','none', ...
%     'HorizontalAlignment','center', ...
%     'FontSize',10, ...
%     'FontWeight','normal');

% =========================================================
% PANEL B - SEASONAL EVOLUTION
% =========================================================

hold(ax1,'on');
box(ax1,'on');

hObs = scatter( ...
    ax1,dateNum,snow,14,WH,'filled', ...
    'MarkerFaceAlpha',0.55, ...
    'MarkerEdgeColor','none');

hMean = plot( ...
    ax1,dates,meanDate,'-o', ...
    'Color',observedColor, ...
    'MarkerFaceColor',observedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

hPred = plot( ...
    ax1,dates,predDate,'--s', ...
    'Color',predictedColor, ...
    'MarkerFaceColor',predictedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

title(ax1,'Seasonal evolution', ...
    'FontWeight','normal');

legend(ax1, ...
    [hObs hMean hPred], ...
    {'Individual observations', ...
     'Observed mean', ...
     'LORO prediction'}, ...
    'Location','northwest', ...
    'FontSize',sty.legend, ...
    'Box','off');

xlim(ax1,datenum([dateStart dateEnd]));

ticks = dateStart:calmonths(1):dateEnd;

ax1.XTick = datenum(ticks);

datetick(ax1,'x','mmm', ...
    'keepticks','keeplimits');

colormap(ax1,cmap);
clim(ax1,WHlimits);

xlabel(ax1,'Date');
ylabel(ax1,'Snow accumulation (cm)');

% =========================================================
% PANEL C - EVOLUTION SINCE RIDGE REFERENCE
% =========================================================

hold(ax2,'on');
box(ax2,'on');

scatter( ...
    ax2,age,snow,14,WH,'filled', ...
    'MarkerFaceAlpha',0.55, ...
    'MarkerEdgeColor','none');

plot( ...
    ax2,ageCenters,meanAge,'-o', ...
    'Color',observedColor, ...
    'MarkerFaceColor',observedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

plot( ...
    ax2,ageCenters,predAge,'--s', ...
    'Color',predictedColor, ...
    'MarkerFaceColor',predictedColor, ...
    'MarkerSize',4, ...
    'LineWidth',2.0);

xlim(ax2,[0 240]);

colormap(ax2,cmap);
clim(ax2,WHlimits);

xlabel(ax2,'Days since reference scan');

ylabel(ax2,'Snow accumulation (cm)');

title(ax2,'Evolution since reference', ...
    'FontWeight','normal');

cb0 = colorbar(ax1,'eastoutside');
cb0.Label.String = 'Sail width / height';
cb0.FontSize = sty.colorbar;

cb1 = colorbar(ax2,'eastoutside');

cb1.Label.String = 'Sail width / height';
cb1.FontSize = sty.colorbar;

% =========================================================
% PANEL D - SAIL GEOMETRY
% =========================================================

hold(ax3,'on');
box(ax3,'on');

scatter( ...
    ax3,W,H,12,snow,'filled', ...
    'MarkerFaceAlpha',0.65, ...
    'MarkerEdgeColor','none');

colormap(ax3,cmap);
clim(ax3,snowColorLimits);

xlabel(ax3,'Sail width (m)');
ylabel(ax3,'Sail height (m)');

title(ax3,'Sail geometry', ...
    'FontWeight','normal');

% ---------------------------------------------------------
% CONSTANT WIDTH-TO-HEIGHT LINES
% ---------------------------------------------------------

xmax = ceil(max(W)+1);
ymax = ceil(max(H));

xlineVals = linspace(0,xmax,300);

whLines = [4 8 12 16];

for j = 1:numel(whLines)

    rr = whLines(j);

    ylineVals = xlineVals/rr;

    valid = ...
        ylineVals>=0 & ...
        ylineVals<=ymax;

    plot( ...
        ax3,xlineVals(valid), ...
        ylineVals(valid),'--', ...
        'Color',[0.45 0.45 0.45], ...
        'LineWidth',0.9);

    ylab = 0.92*ymax;
    xlab = rr*ylab;

    if xlab>0.92*xmax

        xlab = 0.92*xmax;
        ylab = xlab/rr;

    end

    text( ...
        ax3,xlab,ylab, ...
        sprintf('%d',rr), ...
        'FontSize',sty.annotation, ...
        'Color',[0.30 0.30 0.30], ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'BackgroundColor','w', ...
        'Margin',1);

end

xlim(ax3,[0 xmax]);
ylim(ax3,[0 ymax]);

% ---------------------------------------------------------
% SNOW COLORBAR
% ---------------------------------------------------------

cb2 = colorbar(ax3,'eastoutside');

cb2.Label.String = ...
    'Snow accumulation (cm)';

cb2.FontSize = sty.colorbar;

% ---------------------------------------------------------
% MODEL STATISTICS ANNOTATION
% ---------------------------------------------------------

txt = sprintf([ ...
    'LORO CV R^2\n' ...
    'Time: %.2f\n' ...
    'Width / height: %.2f\n' ...
    'Time + width / height: %.2f'], ...
    CVR2(1),CVR2(2),CVR2(3));

text( ...
    ax3,0.97,0.018,txt, ...
    'Units','normalized', ...
    'HorizontalAlignment','right', ...
    'VerticalAlignment','bottom', ...
    'FontSize',sty.annotation, ...
    'Margin',2);

% =========================================================
% COMMON SNOW AXIS LIMITS
% =========================================================

allSnow = [ ...
    snow; ...
    meanDate; ...
    predDate; ...
    meanAge; ...
    predAge];

allSnow = allSnow(isfinite(allSnow));

snowLimits = [ ...
    min(0,floor(min(allSnow)/5)*5), ...
    ceil(max(allSnow)/5)*5];

if snowLimits(2)<=snowLimits(1)

    snowLimits(2) = snowLimits(1)+5;

end

ylim(ax1,snowLimits);
ylim(ax2,snowLimits);

% =========================================================
% COMMON FORMATTING
% =========================================================

for ax = [ax0 ax1 ax2 ax3]

    grid(ax,'off');

    set(ax, ...
        'FontSize',sty.tick, ...
        'TickDir','in', ...
        'TickLength',[0.012 0.012], ...
        'LineWidth',0.8, ...
        'Layer','top');

end

% =========================================================
% Explicit axis fonts, independent of automatic label multipliers.
for hAx = [ax0 ax1 ax2 ax3]
    hAx.FontUnits = 'points';
    hAx.FontName = sty.fontName;
    hAx.FontSize = sty.tick;
    hAx.XLabel.FontSize = sty.label;
    hAx.YLabel.FontSize = sty.label;
    hAx.Title.FontSize = sty.title;
end
for hCb = [cb0 cb1 cb2]
    hCb.Label.FontSize = sty.label;
end
% TWO-BY-TWO LAYOUT
% =========================================================
% Equal plot widths, with tighter spacing between panels.
% Positions are normalized to the figure.
xL = 0.080; xR = 0.535;
yTop = 0.570; yBottom = 0.105;
w = 0.340; h = 0.360;
cbGap = 0.010; cbW = 0.014;

drawnow;
set([ax0 ax1 ax2 ax3],'Units','normalized', ...
    'PositionConstraint','innerposition');
set([cb0 cb1 cb2],'Units','normalized');
cb0.Position = [xR+w+cbGap yTop cbW h];
cb1.Position = [xL+w+cbGap yBottom cbW h];
cb2.Position = [xR+w+cbGap yBottom cbW h];
ax0.Position = [xL yTop w h];
ax1.Position = [xR yTop w h];
ax2.Position = [xL yBottom w h];
ax3.Position = [xR yBottom w h];

% =========================================================
% PANEL LABELS
% =========================================================
axesAll = [ax0 ax1 ax2 ax3];
letters = {'(a)','(b)','(c)','(d)'};
for j = 1:4
    text(axesAll(j),-0.125,1.02,letters{j}, ...
        'Units','normalized','FontSize',sty.panel, ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom','Clipping','off');
end

% =========================================================
% SAVE FIGURE
% =========================================================

exportgraphics( ...
    fig,outputFile,'Resolution',sty.dpi);
% =========================================================
% REPORT
% =========================================================

fprintf('\n====================================================\n');
fprintf('A12 - REPRODUCED SNOW MODEL FIGURE\n');
fprintf('====================================================\n');

fprintf('Ridges:       %d\n',nR);
fprintf('Observations: %d\n',n);

fprintf('Time-only CV R2:     %.4f\n',CVR2(1));
fprintf('Corrected W/H CV R2: %.4f\n',CVR2(2));
fprintf('Combined CV R2:      %.4f\n',CVR2(3));

fprintf('\nFigure saved:\n%s\n',outputFile);

fprintf('\nNo models refitted. Spatial bootstrap completed.\n');

% =========================================================
% SPATIAL ANOMALIES (PANEL A)
% =========================================================
function plotSpatialAnomaly(ax,projectDir,sty)
processedDir = fullfile(projectDir,'processed');
ridgeDir = fullfile(processedDir,'ridge_statistics');
trackedFile = fullfile(processedDir,'ridge_width_corrected.mat');
assert(isfile(trackedFile),'Missing A10 tracked-ridge dataset.');
assert(isfolder(ridgeDir),'Missing A06 ridge statistics folder.');

initialHeightThreshold_m = 1.0;

profileStep_m = 0.5;

profileX_m = (-50:profileStep_m:50)';

backgroundRange_m = [40 50];

minimumProfileCoverage = 0.995;

bootstrapN = 1000;

randomSeed = 60;

showX_m = [-25 25];

% Original color scheme
blue   = [0.16 0.46 0.74];
orange = [0.83 0.42 0.23];
green  = [0.26 0.55 0.34];

dark = [0.10 0.10 0.10];

groupColors = [blue;orange;green];
groupLineStyles = {'-','--','-.'};

groupLabels = { ...
    'FYI, initial H < 1 m', ...
    'FYI, initial H \geq 1 m', ...
    'SYI'};


% =========================================================
% LOAD A10 TRACKED RIDGES
% =========================================================

B = load(trackedFile,'CorrectedObservations');

assert(isfield(B,'CorrectedObservations'), ...
    'Missing CorrectedObservations.');

T = B.CorrectedObservations;

requiredT = { ...
    'RidgeID', ...
    'ScanIndex', ...
    'IceType', ...
    'H_A35_m', ...
    'QCpass', ...
    'Snow30_cm'};

assert(all(ismember( ...
    requiredT,T.Properties.VariableNames)), ...
    'A10 tracked table lacks required variables.');

% Accept the reproduced A10 DateNum schema.
if ismember('DateNum',T.Properties.VariableNames)

    if isdatetime(T.DateNum)

        obsDate = T.DateNum;

    else

        obsDate = datetime( ...
            double(T.DateNum), ...
            'ConvertFrom','datenum');

    end

elseif ismember('Date',T.Properties.VariableNames)

    if isdatetime(T.Date)

        obsDate = T.Date;

    else

        obsDate = datetime( ...
            double(T.Date), ...
            'ConvertFrom','datenum');

    end

else

    error('A10 lacks DateNum or Date.');

end

T.ObservationDate = dateshift(obsDate,'start','day');

% Convert RidgeID robustly from numeric or "R23" format.
ridgeText = string(T.RidgeID);

ridgeNumber = nan(height(T),1);

for j = 1:height(T)

    label = char(strtrim(ridgeText(j)));

    if ~isempty(label) && ...
       (label(1)=='R' || label(1)=='r')

        label = label(2:end);

    end

    ridgeNumber(j) = str2double(label);

end

assert(all(isfinite(ridgeNumber)), ...
    'Could not interpret one or more ridge IDs.');

T.RidgeNumber = ridgeNumber;

% Quality-controlled observations.
valid = ...
    logical(T.QCpass) & ...
    isfinite(double(T.H_A35_m)) & ...
    isfinite(double(T.Snow30_cm)) & ...
    ~isnat(T.ObservationDate);

T = T(valid,:);

T = sortrows(T, ...
    {'RidgeNumber','ObservationDate'});

ids = unique(T.RidgeNumber);

nr = numel(ids);

fprintf('QC observations: %d\n',height(T));
fprintf('Physical ridges: %d\n',nr);

assert(nr==43, ...
    'Expected the 43-ridge tracking cohort.');

% =========================================================
% SPATIAL PROFILE SETTINGS
% =========================================================

x = profileX_m;

nx = numel(x);

bg = ...
    abs(x)>=backgroundRange_m(1) & ...
    abs(x)<=backgroundRange_m(2);

bgLeft = ...
    x>=-backgroundRange_m(2) & ...
    x<=-backgroundRange_m(1);

bgRight = ...
    x>=backgroundRange_m(1) & ...
    x<=backgroundRange_m(2);

% One selected actual snow profile per physical ridge.
P = nan(nx,nr);

group = nan(1,nr);

Nscans = zeros(1,nr);

selectedDate = NaT(1,nr);

background = nan(1,nr);
backgroundLeft = nan(1,nr);
backgroundRight = nan(1,nr);

% =========================================================
% RECONSTRUCT PEAK-SCAN PROFILES
%
% For each tracked ridge:
%
% 1. Read its A06 hydrostatic snow profile.
% 2. Match rows to A10 scan indices.
% 3. Interpolate onto -50:0.5:50 m.
% 4. Reject incomplete profiles.
% 5. Select the actual scan having the maximum
%    A10 Snow30_cm.
% 6. Subtract its own outer reference |x|=40-50 m.
%
% No pointwise maximum over multiple dates.
% =========================================================

for ir = 1:nr

    id = ids(ir);

    rr = T(T.RidgeNumber==id,:);

    ridgeFile = fullfile( ...
        ridgeDir, ...
        sprintf('R%d_statistics.mat',id));

    if ~isfile(ridgeFile)

        warning('R%d statistics file missing.',id);
        continue

    end

    S = load( ...
        ridgeFile,'hydro_profile','profile_limits');

    if ~isfield(S,'hydro_profile') || ...
       ~isfield(S,'profile_limits')

        warning('R%d lacks required spatial profiles.',id);
        continue

    end

    h = double(S.hydro_profile);

    limits = double(S.profile_limits(:));

    if numel(limits)<2 || size(h,2)<3

        warning('R%d has invalid profile geometry.',id);
        continue

    end

    xn = linspace( ...
        limits(1),limits(2),size(h,2))';

    if any(diff(xn)<=0) || ...
       xn(1)>x(1) || xn(end)<x(end)

        warning('R%d insufficient profile range.',id);
        continue

    end

    k = double(rr.ScanIndex(:));

    validK = ...
        isfinite(k) & ...
        k==fix(k) & ...
        k>=1 & ...
        k<=size(h,1);

    rr = rr(validK,:);

    k = k(validK);

    if isempty(k)
        continue
    end

    Q = nan(nx,numel(k));

    for j = 1:numel(k)

        profile = h(k(j),:)';

        good = ...
            isfinite(profile) & isfinite(xn);

        if nnz(good)>2

            Q(:,j) = ...
                interp1( ...
                xn(good), ...
                profile(good), ...
                x,'linear',NaN)*100;

        end

    end

    % Require at least 99.5% spatial coverage.
    complete = ...
        mean(isfinite(Q),1)>=minimumProfileCoverage;

    rr = rr(complete,:);

    Q = Q(:,complete);

    if isempty(Q)
        continue
    end

    % -----------------------------------------------------
    % Select the actual observation with maximum
    % measured/ALS-derived 30-m snow accumulation.
    % -----------------------------------------------------

    [~,best] = max(double(rr.Snow30_cm));

    profile = Q(:,best);

    selectedDate(ir) = rr.ObservationDate(best);

    if any(~isfinite(profile))
        continue
    end

    P(:,ir) = profile;

    Nscans(ir) = size(Q,2);

    % -----------------------------------------------------
    % Ice-type groups using INITIAL tracked sail height.
    % -----------------------------------------------------

    ice = string(rr.IceType(1));

    if any(string(rr.IceType)~=ice)

        P(:,ir) = NaN;
        continue

    end

    if ice=="SYI"

        group(ir) = 3;

    elseif ice=="FYI"

        if double(rr.H_A35_m(1)) < ...
                initialHeightThreshold_m

            group(ir) = 1;

        else

            group(ir) = 2;

        end

    else

        P(:,ir) = NaN;
        continue

    end

    % -----------------------------------------------------
    % Outer reference is from the SAME ridge profile.
    % It is not an independent level-ice observation.
    % -----------------------------------------------------

    background(ir) = mean(profile(bg));

    backgroundLeft(ir) = mean(profile(bgLeft));

    backgroundRight(ir) = mean(profile(bgRight));

end

% =========================================================
% KEEP COMPLETE RIDGE PROFILES
% =========================================================

ok = ...
    all(isfinite(P),1) & ...
    isfinite(group) & ...
    isfinite(background);

P = P(:,ok);

group = group(ok);

background = background(ok);

backgroundLeft = backgroundLeft(ok);
backgroundRight = backgroundRight(ok);

ids = ids(ok);

Nscans = Nscans(ok);

selectedDate = selectedDate(ok);

assert(~isempty(ids), ...
    'No complete ridge profiles reconstructed.');

fprintf('\nComplete ridge profiles: %d\n',numel(ids));

% =========================================================
% INDEPENDENT-RIDGE BOOTSTRAP
%
% One physical ridge is the sampling unit.
% Use a fixed random seed for reproducibility.
% =========================================================

previousRNG = rng;
restoreRNG = onCleanup(@() rng(previousRNG)); %#ok<NASGU>
rng(randomSeed);

ng = 3;

mu = nan(nx,ng);
low = nan(nx,ng);
high = nan(nx,ng);

anom = nan(nx,ng);
alo = nan(nx,ng);
ahi = nan(nx,ng);

Bmean = nan(1,ng);
Blow = nan(1,ng);
Bhigh = nan(1,ng);

counts = zeros(1,ng);

fprintf('\n====================================================\n');
fprintf('A60 - BOOTSTRAPPED SNOW ANOMALIES\n');
fprintf('====================================================\n');

for g = 1:ng

    q = group==g;

    Y = P(:,q);

    b = background(q);

    n = size(Y,2);

    counts(g) = n;

    assert(n>=2, ...
        'Insufficient complete ridges in group %d.',g);

    % Subtract each ridge's own outer reference.
    D = Y-b;

    mu(:,g) = mean(Y,2);

    anom(:,g) = mean(D,2);

    Bmean(g) = mean(b);

    boots = nan(nx,bootstrapN);

    bootsA = nan(nx,bootstrapN);

    bootsB = nan(1,bootstrapN);

    for ib = 1:bootstrapN

        take = randi(n,[1 n]);

        boots(:,ib) = mean(Y(:,take),2);

        bootsA(:,ib) = mean(D(:,take),2);

        bootsB(ib) = mean(b(take));

    end

    low(:,g) = prctile( ...
        boots,2.5,2);

    high(:,g) = prctile( ...
        boots,97.5,2);

    alo(:,g) = prctile( ...
        bootsA,2.5,2);

    ahi(:,g) = prctile( ...
        bootsA,97.5,2);

    Blow(g) = prctile(bootsB,2.5);

    Bhigh(g) = prctile(bootsB,97.5);

    fprintf('%s\n',groupLabels{g});

    fprintf('  N = %d ridges\n',n);

    fprintf( ...
        '  Outer reference = %.2f cm [%.2f, %.2f]\n', ...
        Bmean(g),Blow(g),Bhigh(g));

    [peak,idx] = max(anom(:,g));

    fprintf( ...
        '  Peak anomaly = %.2f cm at %+g m\n', ...
        peak,x(idx));

end


hold(ax,'on');
box(ax,'on');

hProfile = gobjects(1,3);

for g = 1:3

    c = groupColors(g,:);

    patch(ax, ...
        [x;flipud(x)], ...
        [alo(:,g);flipud(ahi(:,g))], ...
        c, ...
        'FaceAlpha',0.10, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    hProfile(g) = plot( ...
        ax,x,anom(:,g),groupLineStyles{g}, ...
        'Color',c, ...
        'LineWidth',1.7, ...
        'DisplayName',sprintf( ...
        '%s (n=%d)', ...
        groupLabels{g},counts(g)));

end

yline(ax,0,'-', ...
    'Color',[0.6 0.6 0.6], ...
    'LineWidth',0.7, ...
    'HandleVisibility','off');

xline(ax,-15,':', ...
    'Color',[0.65 0.65 0.65], ...
    'HandleVisibility','off');

xline(ax,15,':', ...
    'Color',[0.65 0.65 0.65], ...
    'HandleVisibility','off');

xlim(ax,showX_m);

ax.XTick = -20:10:20;

ylim(ax,[-15 75]);

ylabel(ax,'Snow anomaly (cm)');

xlabel(ax,'Distance from crest (m)');

title(ax, ...
    'Snow accumulation relative to background', ...
    'FontWeight','normal');

legend(ax,hProfile, ...
    'Location','northwest', ...
    'FontSize',sty.legend, ...
    'Box','off');


set(ax,'XGrid','off','YGrid','off');
end
