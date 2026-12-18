function e03_plot_figure8()
% Figure 8: Experimental pan-Arctic ridge snow accumulation.
% Applies the MOSAiC FWHM-based snow model to monthly UMD-RDA T60
% ridge geometry.
%
% Reads:
%   <project>/data/UMD-RDA_grid/   (monthly NetCDF files, recursive)
%   <project>/inputs/managua.mat   (Crameri colormap)
%   <project>/processed/UMDRDA_T60_SMLG_monthly.mat
%   <project>/processed/snow_model_fwhm_results.mat
%
% Optional outputs (figure enabled by default):
%   <project>/figures/Fig8_UMD-RDA.png
%   <project>/processed/UMDRDA_T60_snow_AugSep_preOctober_v6.mat
%
% Model used directly:
%   snow (cm) = -11.554666 + 9.418943 * t + 2.463469 * (Wcorr / H)
%   where t = days since 01 Oct of each season / 100.
%   August and September BEFORE this October have negative t.
%   No October baseline subtraction. Snow is clipped to >= 0.
%   and Wcorr = (2/pi) * W_UMD
%
% This script intentionally keeps only the key diagnostics:
%   (a) corrected sail width
%   (b) direct predicted snow accumulation
%   (c) approximate ridge-neighborhood area proxy = 100 * min(1, 30 / spacing)
%   (d) regional-equivalent accumulation proxy
%   (e) absolute snow depth from original SM-LG (MERRA-2/ERA5) and KuLa,
%       shown with predicted ridge accumulation for visual comparison.
%       Ridge model = accumulation, while other curves = absolute depth.
%       Not a direct level-ice-only measurement.
%
% Notes:
% - The width correction is applied explicitly and printed to the command
%   window together with the corresponding uncorrected monthly width.
% - The regional proxy is exploratory:
%       mean[ snow * min(1, 30 / spacing) ]
% - Input files are read only.
% - Lower August/September snow is not guaranteed if the observed W/H is
%   larger; both seasonal date and current geometry influence predictions.

% ------------------------------ SETTINGS --------------------------------
minLatitude = 60;
minCount = 1;
widthCorrection = 2/pi;
neighborhoodWidth_m = 30;
saveFigure = true;
saveData = false;

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.04504;
sty.height       = 9.221;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Arial';
sty.tick         = 11;
sty.label        = 11;
sty.title        = 11;
sty.legend       = 11;
sty.panel        = 10;

originalSMLGLastMonth = datetime(2021,7,1); % Ignore later MERRA-2 extension
% ------------------------------------------------------------------------

P = project_paths();
inputDir = fullfile(P.root,'data','UMD-RDA_grid');
figureDir = P.figures;
processedDir = P.processed;
mapFile = fullfile(P.inputs,'managua.mat');
snowCacheFile = fullfile(processedDir,'UMDRDA_T60_SMLG_monthly.mat');

modelFile = fullfile(processedDir,'snow_model_fwhm_results.mat');
assert(isfile(modelFile),'Missing FWHM calibration: %s',modelFile);
M = load(modelFile,'ModelResults');
b = M.ModelResults.CorrectedCoefficients;
assert(numel(b)==3 && all(isfinite(b)),'Invalid FWHM regression coefficients.');

assert(isfolder(inputDir),'Input folder not found: %s',inputDir);
assert(isfile(mapFile), ...
    'Missing managua colormap: %s',mapFile);

[dates,paths] = discoverMonthlyFiles(inputDir);
nMonths = numel(dates);

lat = double(ncread(paths{1},'latitude'));
x = double(ncread(paths{1},'x_proj'));
y = double(ncread(paths{1},'y_proj'));
assert(isequal(size(lat),[numel(x) numel(y)]), ...
    'Unexpected latitude grid size.');
domain = isfinite(lat) & lat >= minLatitude;
gridSize = size(domain);

% Load Crameri managua colormap
S = load(mapFile);
cmap = [];
if isfield(S,'managua')
    cmap = double(S.managua);
else
    fn = fieldnames(S);
    for k = 1:numel(fn)
        trial = S.(fn{k});
        if isnumeric(trial) && ismatrix(trial) && size(trial,2) == 3
            cmap = double(trial);
            break
        end
    end
end
assert(~isempty(cmap) && size(cmap,2)==3, ...
    'Could not find an Nx3 colormap in %s',mapFile);

% Storage
seasonYear = nan(nMonths,1);
monthsSinceOct = nan(nMonths,1);
nCells = zeros(nMonths,1);
meanWidthRaw_m = nan(nMonths,1);
meanWidthCorr_m = nan(nMonths,1);
meanHeight_m = nan(nMonths,1);
meanSpacing_m = nan(nMonths,1);
meanWH = nan(nMonths,1);
meanSnow_cm = nan(nMonths,1);
meanArea_pct = nan(nMonths,1);
meanRegionalProxy_cm = nan(nMonths,1);

fprintf('\nUMD-RDA T60 / MOSAiC DIRECT SNOW MODEL (SIMPLE SUMMARY)\n');
fprintf('Width correction applied explicitly: Wcorr = (2/pi) * W_UMD = %.6f * W_UMD\n',widthCorrection);
fprintf('Model: snow = %.6f %+.6f*t %+.6f*(Wcorr/H)\n',b(1),b(2),b(3));
fprintf('August-September are BEFORE October (negative t) and shown dotted in snow panels.\n');
fprintf('Input files are read only. saveFigure = %d, saveData = %d\n\n',saveFigure,saveData);

% Only plot seasons for which we actually have an October grid.
% This prevents Aug/Sep 2025 from showing up as a new, incomplete season.
octoberYears = year(dates(month(dates)==10));

for k = 1:nMonths
    d = dates(k);
    mo = month(d);
    % August/September belong to the UPCOMING October, not the previous one.
    if mo==8 || mo==9 || mo>=10
        currentSeasonYear = year(d);
    elseif mo<=5
        currentSeasonYear = year(d)-1;
    else
        continue  % Exclude June and July.
    end
    if ~ismember(currentSeasonYear,octoberYears)
        continue
    end
    seasonYear(k) = currentSeasonYear;
    monthsSinceOct(k) = 12*(year(d)-currentSeasonYear) + mo - 10;

    [Wraw,H,D] = readRidgeMonth(paths{k},domain,gridSize,minCount);

    Wcorr = widthCorrection * Wraw;
    WH = Wcorr ./ H;
    t = days(d - datetime(currentSeasonYear,10,1)) / 100;
    snow = max(0, b(1) + b(2)*t + b(3)*WH);
    areaFrac = min(1, neighborhoodWidth_m ./ D);

    valid = isfinite(Wraw) & isfinite(Wcorr) & isfinite(H) & isfinite(D) & ...
            isfinite(WH) & isfinite(snow) & isfinite(areaFrac) & ...
            Wraw > 0 & H > 0 & D > 0;

    nCells(k) = nnz(valid);
    if any(valid(:))
        meanWidthRaw_m(k) = mean(Wraw(valid));
        meanWidthCorr_m(k) = mean(Wcorr(valid));
        meanHeight_m(k) = mean(H(valid));
        meanSpacing_m(k) = mean(D(valid));
        meanWH(k) = mean(WH(valid));
        meanSnow_cm(k) = mean(snow(valid));
        meanArea_pct(k) = 100*mean(areaFrac(valid));
        meanRegionalProxy_cm(k) = mean(snow(valid).*areaFrac(valid));

        % fprintf('%s: cells=%6d | Wraw=%5.2f m | Wcorr=%5.2f m | H=%4.2f m | D=%6.1f m | W/H=%5.2f | snow=%+6.2f cm | area=%4.1f %% | proxy=%5.2f cm\n', ...
        %    datestr(d,'yyyy-mm'),nCells(k),meanWidthRaw_m(k),meanWidthCorr_m(k), ...
        %    meanHeight_m(k),meanSpacing_m(k),meanWH(k),meanSnow_cm(k), ...
        %    meanArea_pct(k),meanRegionalProxy_cm(k));
    end
end

% Restrict to August-May with valid season labels
keep = isfinite(seasonYear) & isfinite(monthsSinceOct);
dates = dates(keep);
seasonYear = seasonYear(keep);
monthsSinceOct = monthsSinceOct(keep);
nCells = nCells(keep);
meanWidthRaw_m = meanWidthRaw_m(keep);
meanWidthCorr_m = meanWidthCorr_m(keep);
meanHeight_m = meanHeight_m(keep);
meanSpacing_m = meanSpacing_m(keep);
meanWH = meanWH(keep);
meanSnow_cm = meanSnow_cm(keep);
meanArea_pct = meanArea_pct(keep);
meanRegionalProxy_cm = meanRegionalProxy_cm(keep);

allSeasons = unique(seasonYear);
nSeasons = numel(allSeasons);

% Chronological sampling of managua
iColor = round(linspace(1+0.04*(size(cmap,1)-1), ...
                        1+0.96*(size(cmap,1)-1), nSeasons));
seasonColors = cmap(iColor,:);
seasonMarkers = repmat({'o'},1,7);

% Create the five-panel manuscript figure.
fig = figure('Color','w','Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'Name','UMD-RDA snow accumulation: 2018–2025', ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl = tiledlayout(fig,3,2,'TileSpacing','compact','Padding','compact');

ax1 = nexttile(tl,1); hold(ax1,'on'); box(ax1,'on');
ax2 = nexttile(tl,2); hold(ax2,'on'); box(ax2,'on');
ax3 = nexttile(tl,3); hold(ax3,'on'); box(ax3,'on');
ax4 = nexttile(tl,4); hold(ax4,'on'); box(ax4,'on');
ax5 = nexttile(tl,5,[1 2]); hold(ax5,'on'); box(ax5,'on');

legendHandles = gobjects(nSeasons,1);
monthLabels = {'Aug','Sep','Oct','Nov','Dec','Jan','Feb','Mar','Apr','May'};

for j = 1:nSeasons
    sy = allSeasons(j);
    pick = seasonYear == sy;
    [xvals,ord] = sort(monthsSinceOct(pick));
    widthVals = meanWidthCorr_m(pick); widthVals = widthVals(ord);
    snowVals  = meanSnow_cm(pick);      snowVals  = snowVals(ord);
    areaVals  = meanArea_pct(pick);     areaVals  = areaVals(ord);
    proxyVals = meanRegionalProxy_cm(pick); proxyVals = proxyVals(ord);

    % Observed ridge geometry is drawn solid over the entire time range.
    legendHandles(j) = plot(ax1,xvals,widthVals,'-', ...
        'Marker',seasonMarkers{j}, ...
        'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);
    plot(ax3,xvals,areaVals,'-', ...
        'Marker',seasonMarkers{j}, ...
        'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);

    % August/September are unvalidated pre-October snow extrapolations.
    % Connect September -> October with a dotted line as well.
    early = xvals <= 0;
    winter = xvals >= 0;
    if any(early)
        plot(ax2,xvals(early),snowVals(early),':', ...
            'Marker',seasonMarkers{j}, ...
            'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);
        plot(ax4,xvals(early),proxyVals(early),':', ...
            'Marker',seasonMarkers{j}, ...
            'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);
    end
    if any(winter)
        plot(ax2,xvals(winter),snowVals(winter),'-', ...
            'Marker',seasonMarkers{j}, ...
            'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);
        plot(ax4,xvals(winter),proxyVals(winter),'-', ...
            'Marker',seasonMarkers{j}, ...
            'Color',seasonColors(j,:),'LineWidth',0.8,'MarkerSize',4);
    end
end

% Panel (e): absolute background snow depth on UMD-RDA ridge-containing
% cells. No October subtraction is applied to SnowModel-LG or KuLa.
% Only source months <= July 2021 and seasons 2018-19 to 2020-21 enter.
assert(isfile(snowCacheFile), ...
    'Missing monthly snow-depth cache: %s. Run e02_prepare_UMDRDA_snow_context.',snowCacheFile);
[absoluteDepth_cm,sourceN,sourceSeasons] = originalSnowDepthContext(snowCacheFile, ...
    originalSMLGLastMonth,allSeasons);

% Ridge estimates in panel (e) use the SAME 2018-2021 seasons. They are
% modeled accumulation, NOT absolute snow depth (or inferred total snow).
commonSeasons = allSeasons(allSeasons>=2018 & allSeasons<=2020);
meanRidge_cm = nan(1,10);
for im=-2:7
    v = meanSnow_cm(ismember(seasonYear,commonSeasons) & monthsSinceOct==im);
    v = v(isfinite(v));
    if ~isempty(v), meanRidge_cm(im+3) = mean(v); end
end
% Do not show the unvalidated August/September regression in the context panel.
meanRidge_cm(1:2) = NaN;
ridgeContributingSeasons = commonSeasons(arrayfun(@(sy) any(isfinite(meanSnow_cm(seasonYear==sy & monthsSinceOct>=0))),commonSeasons));
hRidge = plot(ax5,-2:7,meanRidge_cm,'-o', ...
    'Color',[0.05 0.05 0.05],'LineWidth',2.2,'MarkerSize',4.8);
% Figure 1 conventions: blue = large-scale products, black = ridge
% estimates; product identity is conveyed by line style, not separate colors.
sourceBlue = [0.15 0.40 0.70];
hMERRA = plot(ax5,-2:7,absoluteDepth_cm(1,:),'-', ...
    'Color',sourceBlue,'LineWidth',1.9);
hERA = plot(ax5,-2:7,absoluteDepth_cm(2,:),'--', ...
    'Color',sourceBlue,'LineWidth',1.9);
hKuLa = plot(ax5,-2:7,absoluteDepth_cm(3,:),'-.o', ...
    'Color',sourceBlue,'LineWidth',2.0,'MarkerSize',4);

fprintf('\nABSOLUTE SNOW DEPTH CONTEXT (2018-2021 only; cm)\n');
fprintf('Month   ridge accum.  MERRA2 depth (n)  ERA5 depth (n)  KuLa depth (n)\n');
for im=1:10
    fprintf('%-3s      %6.2f         %6.2f (%d)       %6.2f (%d)       %6.2f (%d)\n', ...
        monthLabels{im},meanRidge_cm(im), ...
        absoluteDepth_cm(1,im),sourceN(1,im), ...
        absoluteDepth_cm(2,im),sourceN(2,im), ...
        absoluteDepth_cm(3,im),sourceN(3,im));
end

axesAll = [ax1 ax2 ax3 ax4 ax5];
for ax = axesAll
    set(ax,'FontName',sty.fontName,'FontSize',sty.tick,'TickDir','in', ...
        'TickLength',[0.012 0.012],'LineWidth',0.8, ...
        'Box','on','XGrid','off','YGrid','off','Layer','top');
    xlim(ax,[-2 7]);
    ax.XTick = -2:7;
    ax.XTickLabel = monthLabels;
end

ylabel(ax1,'Corrected sail width (m)');
ylabel(ax2,'Snow accumulation (cm)');
ylabel(ax3,'Area fraction (%)');
ylabel(ax4,'Equivalent accumulation (cm)');
ylabel(ax5,'Snow depth / accumulation (cm)');

title(ax1,'Mean FWHM sail width','FontWeight','normal');
title(ax2,'Mean accumulation within 30 m','FontWeight','normal');
title(ax3,'Nominal 30 m ridge-window area','FontWeight','normal');
title(ax4,'Regional-equivalent accumulation','FontWeight','normal');
title(ax5,'Predicted ridge accumulation and regional snow depth (2018-2021)', ...
    'FontWeight','normal');

% Keep accumulation and regional-equivalent axes nonnegative.
% ylim(ax2,[0 max(45,ceil(max(meanSnow_cm,[],'omitnan')/5)*5)]);
ylim(ax5,[0 40]);
ylim(ax3,[0 max(20,ceil(max(meanArea_pct,[],'omitnan')/5)*5)]);
ylim(ax4,[0 max(6,ceil(max(meanRegionalProxy_cm,[],'omitnan')))]);
% Use the same range as panel (b), permitting direct visual comparison.
ylim(ax5,[0 35]);

% Explicit axis fonts, independent of automatic label multipliers.
for hAx = axesAll
    hAx.FontUnits = 'points';
    hAx.FontName = sty.fontName;
    hAx.FontSize = sty.tick;
    hAx.XLabel.FontSize = sty.label;
    hAx.YLabel.FontSize = sty.label;
    hAx.Title.FontSize = sty.title;
end
% Place panel letters separately from titles.
letters = {'(a)','(b)','(c)','(d)'};
for j = 1:4
    text(axesAll(j),-0.10,1.04,letters{j}, ...
        'Units','normalized','FontName',sty.fontName,'FontSize',sty.panel, ...
        'Clipping','off','HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');
end
text(ax5,-0.05,1.04,'(e)', ...
    'Units','normalized','FontName',sty.fontName,'FontSize',sty.panel, ...
    'Clipping','off','HorizontalAlignment','left', ...
    'VerticalAlignment','bottom');

legendLabels = cellstr(compose('%d-%02d',allSeasons,mod(allSeasons+1,100)));
lgd = legend(ax1,legendHandles,legendLabels, ...
    'Location','southoutside','Orientation','horizontal', ...
    'Box','off','FontSize',sty.legend,'NumColumns',7);
lgd.Layout.Tile = 'south';
lgd.Units = 'normalized';
lgd.Position(2) = lgd.Position(2) + 0.015;
% Shared comparison period is stated in the panel title, so keep the legend concise.
contextLabels = { ...
    'Predicted ridge accumulation', ...
    'Snow depth: SM-LG MERRA-2', ...
    'Snow depth: SM-LG ERA5', ...
    'Snow depth: KuLa'};
legend(ax5,[hRidge hMERRA hERA hKuLa],contextLabels, ...
    'Box','off','Location','northwest','FontSize',sty.legend);

drawnow;

if saveFigure
    if ~isfolder(figureDir), mkdir(figureDir); end
    outFigure = fullfile(figureDir,'Fig8_UMD-RDA.png');
    exportgraphics(fig,outFigure,'Resolution',sty.dpi,'BackgroundColor','white');
    fprintf('\nFigure saved:\n%s\n',outFigure);
else
    fprintf('\nFigure displayed but not saved (saveFigure = false).\n');
end

if saveData
    if ~isfolder(processedDir), mkdir(processedDir); end
    results = table(dates,seasonYear,monthsSinceOct,nCells, ...
        meanWidthRaw_m,meanWidthCorr_m,meanHeight_m,meanSpacing_m, ...
        meanWH,meanSnow_cm,meanArea_pct,meanRegionalProxy_cm);
    outData = fullfile(processedDir,'UMDRDA_T60_snow_AugSep_preOctober_v6.mat');
    save(outData,'results','widthCorrection','neighborhoodWidth_m', ...
        'minLatitude','minCount');
    fprintf('Summary data saved:\n%s\n',outData);
end

fprintf('\nWidth-check note:\n');
fprintf('If Wcorr is correct, the ratio mean(Wcorr) / mean(Wraw) should equal 2/pi = %.6f.\n',widthCorrection);
validRatio = isfinite(meanWidthCorr_m) & isfinite(meanWidthRaw_m) & meanWidthRaw_m > 0;
if any(validRatio)
    fprintf('Across plotted months, mean monthly ratio = %.6f.\n', ...
        mean(meanWidthCorr_m(validRatio)./meanWidthRaw_m(validRatio)));
end
fprintf('August/September use t < 0 (days before October 1). Snow is clipped at 0.\n');
fprintf('Dotted segments: snow predictions outside the calibrated season.\n');
fprintf('Raw input datasets are unchanged.\n');
end


% ========================================================================
function [snow_cm,nProducts,sourceSeasons] = originalSnowDepthContext(cacheFile,lastMonth,allSeasons)
% Independent ABSOLUTE snow depth: seasonal mean of monthly spatial means.
% All fields were previously sampled on the UMD-RDA valid ridge-cell mask.
% Ignore model extensions from 2021-2023, even when present in cache.
C = matfile(cacheFile);
cacheInfo = whos(C);
vars = string({cacheInfo.name});
required = ["t","SnowMERRA2","SnowERA5","SnowKuLa", ...
            "daysMERRA2","daysERA5","monthsKuLa"];
assert(all(ismember(required,vars)), ...
    'Snow cache is missing required arrays; rebuild with KuLa importer.');
t=C.t; t=t(:);
seasonList=allSeasons(allSeasons>=2018 & allSeasons<=2020);
seasonMeans=nan(numel(seasonList),10,3);
for k=1:numel(t)
    d=t(k);
    if isnat(d) || d > lastMonth, continue; end
    mo=month(d);
    if mo==8 || mo==9 || mo>=10
        sy=year(d);
    elseif mo<=5
        sy=year(d)-1;
    else
        continue
    end
    row=find(seasonList==sy,1);
    if isempty(row), continue; end
    ix=12*(year(d)-sy)+mo-10+3;
    if ix<1 || ix>10, continue; end
    for p=1:3
        switch p
            case 1
                if C.daysMERRA2(k,1)==0, continue; end
                field=double(C.SnowMERRA2(:,:,k));
            case 2
                if C.daysERA5(k,1)==0, continue; end
                field=double(C.SnowERA5(:,:,k));
            case 3
                if C.monthsKuLa(k,1)==0, continue; end
                field=double(C.SnowKuLa(:,:,k));
        end
        good=isfinite(field) & field>=0;
        if any(good(:))
            seasonMeans(row,ix,p)=100*mean(field(good));
        end
    end
end
snow_cm=nan(3,10);
nProducts=zeros(3,10);
sourceSeasons=cell(3,1);
for p=1:3
    availableRows=squeeze(any(isfinite(seasonMeans(:,:,p)),2));
    sourceSeasons{p}=seasonList(availableRows);
    for im=1:10
        vals=seasonMeans(:,im,p);
        vals=vals(isfinite(vals));
        nProducts(p,im)=numel(vals);
        if ~isempty(vals), snow_cm(p,im)=mean(vals); end
    end
end
end

% ========================================================================
function label = seasonLabel(seasons)
% Compact, explicit list of seasons that actually contribute to the curve.
if isempty(seasons)
    label = 'no available seasons';
    return
end
parts = cellstr(compose('%d-%02d',seasons,mod(seasons+1,100)));
label = strjoin(parts,', ');
end

% ========================================================================
function [dates,paths] = discoverMonthlyFiles(inputDir)
F = [dir(fullfile(inputDir,'**','*.nc')); dir(fullfile(inputDir,'*.nc'))];
codes = zeros(0,1);
paths = cell(0,1);
for q = 1:numel(F)
    name = F(q).name;
    if ~contains(upper(name),'UMDRDA') || ~contains(upper(name),'25000M')
        continue
    end
    token = regexp(name,'(?<!\d)(20\d{4})(?!\d)','match','once');
    if isempty(token), continue; end
    code = str2double(token);
    if mod(code,100) < 1 || mod(code,100) > 12
        continue
    end
    full = fullfile(F(q).folder,name);
    k = find(codes == code,1);
    if isempty(k)
        codes(end+1,1) = code; %#ok<AGROW>
        paths{end+1,1} = full; %#ok<AGROW>
    else
        assert(strcmpi(paths{k},full), ...
            'Different files found for %06d:\n%s\n%s',code,paths{k},full);
    end
end
assert(~isempty(codes),'No matching UMD-RDA monthly NetCDF files found.');
[codes,ord] = sort(codes);
paths = paths(ord);
dates = datetime(floor(codes/100),mod(codes,100),1);
end

% ========================================================================
function [Wraw,H,D] = readRidgeMonth(path,domain,gridSize,minCount)
names = {'sail_W_T60','sail_H_T60','sail_D_T60'};
vals = cell(1,3);
for j = 1:3
    v = double(ncread(path,names{j}));
    n = double(ncread(path,[names{j} '_n']));
    assert(isequal(size(v),gridSize) && isequal(size(n),gridSize), ...
        'Unexpected size for %s in %s',names{j},path);
    good = domain & isfinite(v) & v > 0 & isfinite(n) & n >= minCount;
    v(~good) = NaN;
    vals{j} = v;
end
Wraw = vals{1};
H = vals{2};
D = vals{3};
end
