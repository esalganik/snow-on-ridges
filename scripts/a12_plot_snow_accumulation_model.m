
% =========================================================
% A12 - FIGURE 5: TRACKED-RIDGE SNOW ACCUMULATION
%
% Three-panel analysis of tracked-ridge snow accumulation:
%
% (a) Seasonal snow accumulation evolution
% (b) Snow accumulation since ridge reference scan
% (c) Sail width versus height, colored by snow
%
% Uses ONLY reproduced A11 results.
% No model refitting or recalculation of ridge statistics.
%
% INPUT:
%   processed/snow_model_results.mat
%
% OUTPUT:
%   figures/Fig5_43_ridges.png
%
% =========================================================

clear; close all;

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
    'Position',[0.5 3 12.5 4]);

ax1 = axes('Parent',fig);
ax2 = axes('Parent',fig);
ax3 = axes('Parent',fig);

annotation(fig,'textbox', ...
    [0.25 0.947 0.50 0.035], ...
    'String',sprintf( ...
    '%d tracked ridges | %d observations',nR,n), ...
    'EdgeColor','none', ...
    'HorizontalAlignment','center', ...
    'FontSize',10, ...
    'FontWeight','normal');

% =========================================================
% PANEL A - SEASONAL EVOLUTION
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
    'FontSize',9, ...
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
% PANEL B - EVOLUTION SINCE RIDGE REFERENCE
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

cb1 = colorbar(ax2,'eastoutside');

cb1.Label.String = 'Sail width / height';
cb1.FontSize = 9;

% =========================================================
% PANEL C - SAIL GEOMETRY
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
        'FontSize',8, ...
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

cb2.FontSize = 9;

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
    'FontSize',8, ...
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

for ax = [ax1 ax2 ax3]

    grid(ax,'on');

    set(ax, ...
        'FontSize',10, ...
        'TickDir','in', ...
        'TickLength',[0.012 0.012], ...
        'LineWidth',0.8, ...
        'Layer','top');

end

% =========================================================
% ORIGINAL A41 PARAMETRIC LAYOUT
% =========================================================

layout.leftMargin       = 0.060;
layout.rightMargin      = 0.079;
layout.bottomMargin     = 0.190;
layout.topMargin        = 0.145;

layout.panelGap         = 0.058;
layout.afterColorbarGap = 0.075;

layout.colorbarGap      = 0.010;
layout.colorbarWidth    = 0.010;

layout.panelWeights = [1.00 0.89 0.75];

freeWidth = ...
    1-layout.leftMargin-layout.rightMargin ...
    -layout.panelGap-layout.afterColorbarGap ...
    -2*layout.colorbarGap ...
    -2*layout.colorbarWidth;

assert(freeWidth>0, ...
    'Invalid figure layout dimensions.');

panelWidths = ...
    freeWidth*layout.panelWeights/ ...
    sum(layout.panelWeights);

panelBottom = layout.bottomMargin;

panelHeight = ...
    1-layout.bottomMargin-layout.topMargin;

x1 = layout.leftMargin;

x2 = x1+panelWidths(1)+layout.panelGap;

xCB1 = ...
    x2+panelWidths(2)+layout.colorbarGap;

x3 = ...
    xCB1+layout.colorbarWidth+ ...
    layout.afterColorbarGap;

xCB2 = ...
    x3+panelWidths(3)+layout.colorbarGap;

pos1 = [ ...
    x1 panelBottom panelWidths(1) panelHeight];

pos2 = [ ...
    x2 panelBottom panelWidths(2) panelHeight];

pos3 = [ ...
    x3 panelBottom panelWidths(3) panelHeight];

posCB1 = [ ...
    xCB1 panelBottom ...
    layout.colorbarWidth panelHeight];

posCB2 = [ ...
    xCB2 panelBottom ...
    layout.colorbarWidth panelHeight];

% Apply colorbar positions before restoring axes.

drawnow;

set( ...
    [ax1 ax2 ax3], ...
    'Units','normalized', ...
    'PositionConstraint','innerposition');

set( ...
    [cb1 cb2], ...
    'Units','normalized');

cb1.Position = posCB1;
cb2.Position = posCB2;

ax1.Position = pos1;
ax2.Position = pos2;
ax3.Position = pos3;

% =========================================================
% PANEL LABELS
% =========================================================

labelX = -0.125;
labelY = 1.02;

text(ax1,labelX,labelY,'(a)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

text(ax2,labelX,labelY,'(b)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

text(ax3,labelX,labelY,'(c)', ...
    'Units','normalized', ...
    'FontSize',9, ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','bottom', ...
    'Clipping','off');

% =========================================================
% SAVE FIGURE
% =========================================================

exportgraphics( ...
    fig,outputFile,'Resolution',300);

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

fprintf('\nNo models refitted.\n');
