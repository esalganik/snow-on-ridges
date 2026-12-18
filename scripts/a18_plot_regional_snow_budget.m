% A18 - FIGURE 7: REGIONAL SNOW ACCUMULATION AND SNOW DEPTH
% (a-c) Regional predictions from A17.
% (d) Reconstructed snow depth using IMB-based initial snow depths.
% Output: figures/Fig7_snow_budget.png
clear; close all;

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.07928;
sty.height       = 7.508;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 9;
sty.label        = 10;
sty.title        = 10;
sty.legend       = 9;
sty.panel        = 10;

projectDir = fileparts(fileparts(mfilename('fullpath')));
processedDir = fullfile(projectDir,'processed');
regionalFile = fullfile(processedDir,'regional','regional_snow_predictions.mat');
fIMB = fullfile(processedDir,'A13_IMB_snow_ice_processed.mat');
figureDir = fullfile(projectDir,'figures');
figureFile = fullfile(figureDir,'Fig7_snow_budget.png');
assert(isfile(regionalFile),'Missing A17 regional predictions.');
assert(isfile(fIMB),'Missing IMB data.');
if ~isfolder(figureDir), mkdir(figureDir); end
% Original color scheme
blue   = [0.16 0.46 0.74];
orange = [0.83 0.42 0.23];
green  = [0.26 0.55 0.34];

dark = [0.10 0.10 0.10];

groupColors = [blue;orange;green];
groupLineStyles = {'-','--','-.'};

regionalGroupLabels = { ...
    'FYI, H < 1 m', ...
    'FYI, H \geq 1 m', ...
    'SYI'};

requiredA17 = { ...
    'scanDates', ...
    'snow_sup', ...
    'frac_sup', ...
    'E_sup', ...
    'snow_mean_all_sup', ...
    'frac_tot_sup', ...
    'E_tot_sup'};

A = load(regionalFile,requiredA17{:});
assert(all(isfield(A,requiredA17)), ...
    'A17 MAT lacks required saved predictions.');

scanDates = A.scanDates(:);

snow_sup = A.snow_sup;

frac_sup = A.frac_sup;

E_sup = A.E_sup;

snow_mean_all_sup = A.snow_mean_all_sup(:);

frac_tot_sup = A.frac_tot_sup(:);

E_tot_sup = A.E_tot_sup(:);

nd = numel(scanDates);

assert(nd==15, ...
    'Expected 15 regional surveys.');

assert(isequal(size(snow_sup),[nd 3]), ...
    'Unexpected A17 snow prediction dimensions.');

assert(isequal(size(frac_sup),[nd 3]), ...
    'Unexpected A17 coverage dimensions.');

assert(isequal(size(E_sup),[nd 3]), ...
    'Unexpected A17 regional-equivalent dimensions.');

assert(max(abs( ...
    sum(frac_sup,2)-frac_tot_sup))<1e-10, ...
    'A17 nominal coverage totals inconsistent.');

assert(max(abs( ...
    sum(E_sup,2,'omitnan')-E_tot_sup))<1e-10, ...
    'A17 regional-equivalent totals inconsistent.');

fprintf('Regional scans: %d\n',nd);

fprintf('May 2020 snow: %.2f cm\n', ...
    snow_mean_all_sup(end));

fprintf('May 2020 nominal coverage: %.1f %%\n', ...
    100*frac_tot_sup(end));

fprintf('May 2020 regional equivalent: %.2f cm\n', ...
    E_tot_sup(end));

R = load(regionalFile,'RegionalSnowSummary','Ngrp_sup');
T = R.RegionalSnowSummary;
scan = dateshift(datetime(T.Date(:)),'start','day');
if ~isempty(scan.TimeZone), scan.TimeZone = ''; end
n = numel(scan);
assert(n==15 && all(diff(scan)>days(0)), ...
    'Expected 15 chronologically ordered ALS surveys.');

sampleKm     = double(T.ValidLength_km(:));
numCrossings = sum(double(R.Ngrp_sup),2);
density      = numCrossings ./ sampleKm;
accumulation = double(T.SupportedSnow_cm(:));
fRidge       = double(T.SupportedFraction(:));
assert(all(isfinite(density) & density>0) && ...
       all(isfinite(accumulation)) && ...
       all(isfinite(fRidge) & fRidge>=0 & fRidge<=1), ...
       'Invalid regional prediction fields.');

I = load(fIMB,'imbTime','buoySnowCM','labels','snowIncluded');
t = dateshift(datetime(I.imbTime(:)),'start','day');
if ~isempty(t.TimeZone), t.TimeZone = ''; end
snow     = double(I.buoySnowCM);
labels   = strtrim(string(I.labels(:)));
included = logical(I.snowIncluded(:));
assert(isequal(size(snow),[numel(labels),numel(t)]), ...
    'Unexpected IMB matrix dimensions.');
snow(~included,:) = NaN;
snow(~isfinite(snow) | snow<0) = NaN;

ridgeIDs    = ["DTC11","DTC12","DTC15","DTC22","DTC24","DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
levelIDs    = ["DTC08","DTC09","DTC10","DTC20","DTC33","DTC44","T63","T70"];
thickIDs    = ["T62","T63","T64","T66","T70","T58","T67","T74","T75","T76"];
thickM      = [0.82,1.06,1.74,0.40,0.45,1.57,1.44,1.67,1.65,1.51];
nonRidge = included & ismember(labels,[levelIDs,thickIDs(thickM<2)]) & ...
    ~ismember(labels,[ridgeIDs,deformedIDs]);

[daysIMB,~,dateGroup] = unique(t);
meanIMB = nan(numel(daysIMB),1);
for j = 1:numel(daysIMB)
    buoyMean = mean(snow(nonRidge,dateGroup==j),2,'omitnan');
    valid = isfinite(buoyMean);
    if nnz(valid) >= 2
        meanIMB(j) = mean(buoyMean(valid));
    end
end

seedDate = datetime(2019,10,10);
cohortDates = [seedDate; scan(2:end)];
cohortSnow = nan(n,1);
for k = 1:n
    idx = find(daysIMB==cohortDates(k));
    assert(isscalar(idx) && isfinite(meanIMB(idx)), ...
        'No valid non-ridge IMB snow depth for %s.',datestr(cohortDates(k)));
    cohortSnow(k) = meanIMB(idx);
end
background = cohortSnow;

liveDensity = zeros(n,1);
initialSnow = nan(n,1);
for k = 1:n
    if k==1
        liveDensity(1) = density(1);
    else
        delta = density(k) - density(k-1);
        if delta >= 0
            liveDensity(k) = delta;
        else
            liveDensity(1:k-1) = liveDensity(1:k-1) * density(k) / density(k-1);
        end
    end
    initialSnow(k) = sum(liveDensity .* cohortSnow) / sum(liveDensity);
end

ridgeDepth = accumulation + initialSnow;
localEnhancement = ridgeDepth - background;
regionalMean = fRidge .* ridgeDepth + (1-fRidge) .* background;
fSnowRidge = fRidge .* ridgeDepth ./ regionalMean;
assert(all(abs(fSnowRidge + (1-fRidge).*background./regionalMean - 1) < 1e-10), ...
    'Snow-volume fractions must sum to unity.');

cBlue   = [0.20 0.43 0.64];
cOrange = [0.77 0.43 0.16];
cGray   = [0.55 0.58 0.62];
cDark   = [0.18 0.25 0.33];


% Four panels, matching Figure 5 typography and no gridlines.
fig = figure('Color','w','Units','inches','Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
% PANEL (a): REGIONAL MEAN SNOW ACCUMULATION
% =========================================================

ax2 = nexttile(tl,1);

hold(ax2,'on');
box(ax2,'on');

hLocal = gobjects(1,4);

for g = 1:3

    hLocal(g) = plot( ...
        ax2,scanDates,snow_sup(:,g),groupLineStyles{g}, ...
        'Color',groupColors(g,:), ...
        'LineWidth',1.6, ...
        'DisplayName',regionalGroupLabels{g});

end

hLocal(4) = plot( ...
    ax2,scanDates,snow_mean_all_sup,'-', ...
    'Color',dark, ...
    'LineWidth',2.0, ...
    'DisplayName','All ridges');

ylabel(ax2,'Snow accumulation (cm)');

title(ax2, ...
    'Mean accumulation within 30 m', ...
    'FontWeight','normal');

legend(ax2,hLocal, ...
    'Location','northwest', ...
    'FontSize',sty.legend, ...
    'Box','off');

% =========================================================
% PANEL (b): NOMINAL 30-M COVERAGE
% =========================================================

ax3 = nexttile(tl,2);

hold(ax3,'on');
box(ax3,'on');

ha = area( ...
    ax3,scanDates,100*frac_sup, ...
    'LineStyle','-', ...
    'EdgeColor',[0.35 0.35 0.35], ...
    'LineWidth',0.5);

for g = 1:3

    ha(g).FaceColor = groupColors(g,:);

    ha(g).FaceAlpha = 0.28;

end

hTotal = plot( ...
    ax3,scanDates,100*frac_tot_sup,'-', ...
    'Color',dark, ...
    'LineWidth',1.9, ...
    'DisplayName','All ridges');

ylabel(ax3,'Nominal area fraction (%)');

title(ax3, ...
    'Nominal ridge-window coverage', ...
    'FontWeight','normal');

legend(ax3,[ha(:);hTotal], ...
    {'FYI, H < 1 m', ...
     'FYI, H \geq 1 m', ...
     'SYI', ...
     'All ridges'}, ...
    'Location','northwest', ...
    'FontSize',sty.legend, ...
    'Box','off');

% =========================================================
% PANEL (c): REGIONAL-EQUIVALENT SNOW
% =========================================================

ax4 = nexttile(tl,3);

hold(ax4,'on');
box(ax4,'on');

for g = 1:3

    plot( ...
        ax4,scanDates,E_sup(:,g),groupLineStyles{g}, ...
        'Color',groupColors(g,:), ...
        'LineWidth',1.5, ...
        'HandleVisibility','off');

end

plot( ...
    ax4,scanDates,E_tot_sup,'-', ...
    'Color',dark, ...
    'LineWidth',2.2, ...
    'HandleVisibility','off');

ylabel(ax4, ...
    'Regional-equivalent accumulation (cm)');

title(ax4, ...
    'Regional-equivalent accumulation', ...
    'FontWeight','normal');


% PANEL (d): reconstructed snow depth
ax1 = nexttile(tl,4);
hold(ax1,'on');
box(ax1,'on');
p1 = plot(ax1,scan,ridgeDepth,'-','Color',cBlue,'LineWidth',1.6);
p2 = plot(ax1,scan,background,'-','Color',cOrange,'LineWidth',1.6);
p3 = plot(ax1,scan,accumulation,'--','Color',cGray,'LineWidth',1.6);

ylim(ax1,[0 40]);
ylabel(ax1,'Snow depth / accumulation (cm)');
title(ax1,'Reconstructed snow depth','FontWeight','normal');
legend(ax1,[p1,p2,p3],{'Ridge snow depth','Non-ridge snow depth (IMB)','Ridge accumulation (ALS)'}, ...
    'Location','northwest','Box','off','FontSize',sty.legend);

% COMMON MANUSCRIPT FORMATTING
% =========================================================

axesAll = [ax2 ax3 ax4 ax1];

for ax = axesAll

    set(ax, ...
        'FontSize',sty.tick, ...
        'TickDir','in', ...
        'TickLength',[0.012 0.012], ...
        'LineWidth',0.8, ...
        'Box','on', ...
        'XGrid','off', ...
        'YGrid','off', ...
        'Layer','top');

end

monthTicks = ...
    datetime(2019,10,1): ...
    calmonths(1):datetime(2020,5,1);

for ax = axesAll

    ax.XTick = monthTicks;
    ax.XTickLabel = cellstr(datestr(monthTicks,'mmm'));
    ax.XAxis.SecondaryLabel.Visible = 'off';

    xlim(ax, ...
        [datetime(2019,10,1) ...
         scan(end)+days(6)]);

end

xlabel(ax1,'Date');
xlabel(ax2,'Date');
xlabel(ax3,'Date');
xlabel(ax4,'Date');

for ax = axesAll
    ax.YLabel.FontSize = sty.label;
    ax.XLabel.FontSize = sty.label;
    ax.Title.FontSize = sty.title;
end

ylim(ax2,[0 27]);
yticks(ax2,0:5:25);

ax3.YLim = [0 max( ...
    30,ceil(max(100*frac_tot_sup)/5)*5)];

ax4.YLim = [0 max( ...
    5,ceil(max(E_tot_sup)*1.07))];

% Panel labels
letters = {'(a)','(b)','(c)','(d)'};

for j = 1:4

    text(axesAll(j), ...
        -0.11,1.04,letters{j}, ...
        'Units','normalized', ...
        'FontSize',sty.panel, ...
        'Clipping','off', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');

end


exportgraphics(fig,figureFile,'Resolution',sty.dpi,'BackgroundColor','white');
fprintf('Saved: %s\n',figureFile);
fprintf('May ridge-neighborhood snow depth: %.2f cm\n',ridgeDepth(end));
fprintf('May non-ridge snow depth (IMB): %.2f cm\n',background(end));
fprintf('May local ridge minus non-ridge depth: %.2f cm\n',localEnhancement(end));
fprintf('May ridge-neighborhood snow-volume share: %.1f%%\n',100*fSnowRidge(end));
fprintf('May nominal ridge-neighborhood area fraction: %.1f%%\n',100*fRidge(end));