% Figure S4. Ridge-neighborhood snow depth and regional snow-volume partition.
% Output: figures/FigS4.png

clc;
clearvars;
close all;

P = project_paths();
fRegional = fullfile(P.processed,'regional','regional_snow_predictions.mat');
fIMB      = fullfile(P.processed,'A13_IMB_snow_ice_processed.mat');
assert(isfile(fRegional),'Missing regional predictions: %s',fRegional);
assert(isfile(fIMB),'Missing IMB data: %s',fIMB);

R = load(fRegional,'RegionalSnowSummary','Ngrp_sup');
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

fig = figure('Color','w','Units','centimeters','Position',[3 3 25.5 11.0]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

xLeft  = scan(1) - days(8);
xRight = scan(end) + days(23);
monthTicks = datetime(2019,10:12,1);
monthTicks = [monthTicks datetime(2020,1:5,1)];
monthLabs  = {'Oct','Nov','Dec','Jan','Feb','Mar','Apr','May'};

ax1 = nexttile(1);
hold(ax1,'on');
box(ax1,'on');
p1 = plot(ax1,scan,ridgeDepth,'-o','Color',cBlue,'LineWidth',1.8, ...
    'MarkerSize',4.8,'MarkerFaceColor',cBlue);
p2 = plot(ax1,scan,background,'-','Color',cOrange,'LineWidth',1.8);
p3 = plot(ax1,scan,accumulation,'--','Color',cGray,'LineWidth',1.8);
styleAxis(ax1,xLeft,xRight,monthTicks,monthLabs);
ylim(ax1,[0 40]);
ylabel(ax1,'Snow depth / accumulation (cm)');
title(ax1,'Ridge-neighborhood and non-ridge snow depth','FontWeight','normal');
legend(ax1,[p1,p2,p3],{'Ridge snow depth','Non-ridge snow depth (IMB)','Ridge accumulation (ALS)'}, ...
    'Location','northwest','Box','off','FontSize',10.5);
endLabel(ax1,scan(end)+days(3),ridgeDepth(end),sprintf('%.1f',ridgeDepth(end)),cBlue);
endLabel(ax1,scan(end)+days(3),background(end),sprintf('%.1f',background(end)),cOrange);
endLabel(ax1,scan(end)+days(3),accumulation(end),sprintf('%.1f',accumulation(end)),cGray);
% Panel label follows the placement used in the manuscript figures.
text(ax1,-0.12,1.03,'(a)','Units','normalized','FontName','Arial', ...
    'FontSize',11,'FontWeight','normal','Clipping','off', ...
    'HorizontalAlignment','left','VerticalAlignment','bottom');

ax2 = nexttile(2);
hold(ax2,'on');
box(ax2,'on');
p4 = plot(ax2,scan,100*fRidge,'--','Color',cGray,'LineWidth',1.9);
p5 = plot(ax2,scan,100*fSnowRidge,'-o','Color',cDark,'LineWidth',1.9, ...
    'MarkerSize',4.8,'MarkerFaceColor',cDark);
styleAxis(ax2,xLeft,xRight,monthTicks,monthLabs);
ylim(ax2,[0 50]);
ylabel(ax2,'Fraction of regional total (%)');
title(ax2,'Ridge-neighborhood area and snow volume','FontWeight','normal');
legend(ax2,[p4,p5],{'Ridge-neighborhood area','Ridge snow volume'}, ...
    'Location','northwest','Box','off','FontSize',10.5);
endLabel(ax2,scan(end)+days(3),100*fSnowRidge(end),sprintf('%.0f%%',100*fSnowRidge(end)),cDark);
endLabel(ax2,scan(end)+days(3),100*fRidge(end),sprintf('%.0f%%',100*fRidge(end)),cGray);
text(ax2,-0.12,1.03,'(b)','Units','normalized','FontName','Arial', ...
    'FontSize',11,'FontWeight','normal','Clipping','off', ...
    'HorizontalAlignment','left','VerticalAlignment','bottom');
% Keep the snow-depth contrast annotation below both area/volume curves.
% text(ax2,datetime(2020,3,18),5.5, ...
%     sprintf('May snow-depth difference: %.1f cm',localEnhancement(end)), ...
%     'FontName','Arial','FontSize',10.5,'Color',cDark, ...
%     'HorizontalAlignment','center','VerticalAlignment','middle');

if ~isfolder(P.figures), mkdir(P.figures); end
outFile = fullfile(P.figures,'FigS4.png');
exportgraphics(fig,outFile,'Resolution',300,'BackgroundColor','white');

fprintf('Saved: %s\n',outFile);
fprintf('May ridge-neighborhood snow depth: %.2f cm\n',ridgeDepth(end));
fprintf('May non-ridge snow depth (IMB): %.2f cm\n',background(end));
fprintf('May local ridge minus non-ridge depth: %.2f cm\n',localEnhancement(end));
fprintf('May ridge-neighborhood snow-volume share: %.1f%%\n',100*fSnowRidge(end));
fprintf('May nominal ridge-neighborhood area fraction: %.1f%%\n',100*fRidge(end));

function styleAxis(ax,x1,x2,monthTicks,monthLabs)
set(ax,'FontName','Arial','FontSize',11,'TickDir','in', ...
    'TickLength',[0.012 0.012],'LineWidth',0.8, ...
    'Box','on','XGrid','off','YGrid','off','Layer','top');
xlim(ax,[x1 x2]);
ax.XTick = monthTicks;
ax.XTickLabel = monthLabs;
end

function endLabel(ax,x,y,str,col)
text(ax,x,y,str,'FontName','Arial','FontSize',10.5,'Color',col, ...
    'HorizontalAlignment','left','VerticalAlignment','middle');
end
