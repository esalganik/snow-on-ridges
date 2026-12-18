function c06_figure3()
% Figure 4: Magnaprobe validation using aligned ALS and ROV observations.

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.05152;
sty.height       = 5.258;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 8;
sty.label        = 9;
sty.title        = 9;
sty.legend       = 8;
sty.panel        = 9;
sty.annotation   = 8;
sty.colorbar     = 9;
sty.mapLegend    = 7.5;

root = fileparts(fileparts(mfilename('fullpath')));
alsFile = fullfile(root,'processed','r1_als_aligned_rebuilt.mat');
rovFile = fullfile(root,'processed','r1_rov_registered_rebuilt.mat');
assert(isfile(alsFile) && isfile(rovFile), ...
    'Processed ALS/ROV missing. Run run_r1 first.');
A = load(alsFile,'fb_fr_aligned','t','h_mod','x_reg','y_reg');
V = load(rovFile,'d_fr_reg','x_rov_reg','y_rov_reg','t_ROV');
fb_fr_aligned=A.fb_fr_aligned; t=A.t; h_mod=A.h_mod;
x_reg=A.x_reg; y_reg=A.y_reg;
d_fr_reg=V.d_fr_reg; x_rov_reg=V.x_rov_reg; y_rov_reg=V.y_rov_reg;
t_ROV = V.t_ROV;
clear A V
% The CSV folder lives inside the project, next to run_r1.m.
dataDir = fullfile(root,'data','Transect ridge');
figureDir = fullfile(root,'figures');
if ~isfolder(figureDir), mkdir(figureDir); end
project = { ...
    fullfile(dataDir,'FR1-1 20200108-PS122-2_19-107', ...
       'magna+gem2-transect-20200108_PS122-2_19-107_ridgeFR1.csv'); ...
    fullfile(dataDir,'FR1-2 20200119-PS122-2_20-124', ...
       'magna+gem2-transect-20200119_PS122-2_20-124_ridgeFR1.csv'); ...
    fullfile(dataDir,'FR1-3 20200221PS122-2_25-122', ...
       'magna+gem2-transect-20200221_PS122-2_25-122_ridgeFR1.csv')};
for iFile = 1:numel(project)
    assert(isfile(project{iFile}), ...
        'Missing MagnaProbe transect CSV: %s', project{iFile});
end
dateLabel = {
    '08 Jan'
    '19 Jan'
    '21 Feb'
};
% Magnaprobe measurement dates
mpDate = datetime({'08-Jan-2020';'19-Jan-2020';'21-Feb-2020'});

% Select the nearest ALS survey to each Magnaprobe measurement
alsDate = NaT(size(mpDate));
for i = 1:numel(mpDate)
    [~,idx] = min(abs(t(:)-mpDate(i)));
    alsDate(i) = t(idx);
end

alsDateLabel = cellstr(datestr(alsDate,'dd mmm'));
nDate = numel(alsDate);

% Match dates by their actual values instead of relying on scan numbers.
referenceDate = datetime(2019,11,12);
assert(numel(t)==12 && size(fb_fr_aligned,3)==12 && numel(h_mod)==12, ...
    'Expected the original 12-survey Figure 1 aligned time series.');
[hasBaseline,baselineIdx] = ismember(referenceDate,t(:));
[hasVisits,visitIdx] = ismember(alsDate,t(:));
assert(hasBaseline && all(hasVisits), ...
    'Reference or visit ALS survey is missing from fb_fr_aligned/t.');
assert(isequal(size(fb_fr_aligned,1),numel(y_reg)) && ...
       isequal(size(fb_fr_aligned,2),numel(x_reg)), ...
       'Aligned-map dimensions do not match x_reg/y_reg.');
fprintf('\nFigure 3 ALS data used for Magnaprobe validation:\n');
fprintf('Reference: %s, aligned index %d\n',datestr(referenceDate,'dd mmm yyyy'),baselineIdx);
for i = 1:nDate
    fprintf('  Magnaprobe %s / ALS %s: %+g days, aligned index %d\n', ...
        datestr(mpDate(i),'dd mmm yyyy'), datestr(alsDate(i),'dd mmm yyyy'), ...
        days(alsDate(i)-mpDate(i)),visitIdx(i));
end
% Use the same Mallett (2025) seasonal density in BOTH ALS estimates.
% tDensity is the number of days since 1 August of the current snow season.
rhoWater = 1024;
rhoSnow = nan(nDate,1);
for i = 1:nDate
    snowYear = year(alsDate(i));
    if month(alsDate(i)) < 8
        snowYear = snowYear-1;
    end
    tDensity = days(alsDate(i)-datetime(snowYear,8,1));
    rhoSnow(i) = 239.78 + 0.35*tDensity;
end
alpha = rhoSnow/rhoWater;
hydroFactor = rhoWater./(rhoWater-rhoSnow);
fprintf('Snow density (Mallett; kg m^-3):\n');
for i = 1:nDate
    fprintf('  %s ALS: %.1f\n',alsDateLabel{i},rhoSnow(i));
end
% Comparison regions
% Sail and keel footprints follow the spatially varying boundaries used
% in Figure 3. The keel footprint is fixed in time but varies along ridge.
% Same sail boundaries as Figure 3: search crest within +/-10 m,
% retain crests above (modal freeboard + 0.6 m), and interpolate
% crossings at (modal freeboard + 0.45 m) on both sides.
crestSearchLimits = [-10 10];
crestThreshold = 0.6;
sailEdgeAboveMode = 0.45;
sailEdgeSmoothRows = 5;
% Plot settings
profileXLimits = [-20 25];
profileYLimits = [-0.1 1.7];
% Additional map space above and below each transect
mapVerticalMargin = 2.5;   % m
% Sail boundaries on spatial panels
sailEdgeColour = [0.35 0.35 0.35];
% Only the colour scale is limited; data are not removed
accumulationColourLimits = [0 1.4];
% Line colours for profile panels
cMP = [0.0000 0.4470 0.7410];
cHydro = [0.4660 0.6740 0.1880];
% Common colormap for hydrostatic ALS accumulation and Magnaprobe depths
% load("davos.mat")
% accumulationColormap = flipud(davos);
mapFile = fullfile(root,'inputs','nuuk.mat');
assert(isfile(mapFile),'Missing Figure 3 colormap: %s',mapFile);
mapData = load(mapFile,'nuuk');
nuuk = mapData.nuuk;
accumulationColormap = flipud(nuuk);
xRaw = cell(nDate,1);
yRaw = cell(nDate,1);
sn = cell(nDate,1);
for i = 1:nDate
    T = readtable(project{i});
    xRaw{i} = table2array(T(:,4));
    yRaw{i} = table2array(T(:,5));
    sn{i} = table2array(T(:,6));
    xRaw{i} = xRaw{i}(:);
    yRaw{i} = yRaw{i}(:);
    sn{i} = sn{i}(:);
end
% Coordinate transformation
x1 = -365.314;
y1 = -259.354;
x2 = -416.316;
y2 = -309.855;
theta = -90-atand((y2-y1)/(x2-x1));
R = [
    cosd(theta) -sind(theta)
    sind(theta)  cosd(theta)
];
% Final FR1 coordinate corrections
offsetX = [2.5 -1.0 2.5];
offsetY = [-2.5 0.0 2.0];
Xqr = cell(nDate,1);
Yqr = cell(nDate,1);
for i = 1:nDate
    xTransect = -yRaw{i};
    yTransect =  xRaw{i};
    XY = [xTransect+x1, yTransect+y1];
    rotXY = XY*R';
    Xqr{i} = rotXY(:,1)+39+offsetX(i);
    Yqr{i} = rotXY(:,2)+16+offsetY(i);
end
% Common y-range for all spatial panels
commonYLimits = [-32 -12];
% Exactly the same aligned 0.5 m ALS maps as Figure 3.
% Baseline: 12 November 2019.
% Visits: first ALS survey on or after each Magnaprobe measurement.
baselineMap = fb_fr_aligned(:,:,baselineIdx);
visitMap = cell(nDate,1);
for i = 1:nDate
    visitMap{i} = fb_fr_aligned(:,:,visitIdx(i));
end
% Sample aligned ALS freeboard at Magnaprobe locations
% Bilinear interpolation, consistent with registration tests

fbBaseline = cell(nDate,1);
fbVisit = cell(nDate,1);

for i = 1:nDate

    fbBaseline{i} = interp2( ...
        x_reg, y_reg, baselineMap, ...
        Xqr{i}, Yqr{i}, 'linear', NaN);

    fbVisit{i} = interp2( ...
        x_reg, y_reg, visitMap{i}, ...
        Xqr{i}, Yqr{i}, 'linear', NaN);

end
% Spatially varying keel edges using the same ROV processing as Figure 3
% The mean edge position at each along-ridge coordinate is calculated from
% all valid ROV surveys and then smoothed along y.
cor = [0 0.03 0.375 -0.1075 0.4 0.0375 -0.04 -0.1575 0.10];
assert(numel(cor)==numel(t_ROV), ...
    'ROV correction count does not match survey count.');
rovSmoothStep = 6;
B = ones(rovSmoothStep)/rovSmoothStep^2;
nROV = numel(t_ROV);
d_fr_sm = nan(size(d_fr_reg));
for i = 1:nROV
    d_fr_sm(:,:,i) = conv2(d_fr_reg(:,:,i)+cor(i),B,'same');
end
nROVRow = numel(y_rov_reg);
min_left_idx = nan(nROVRow,nROV);
min_right_idx = nan(nROVRow,nROV);
for i = 1:nROV
    for j = 1:nROVRow
        z = -d_fr_sm(j,:,i);
        zClean = z;
        zClean(x_rov_reg < -25 | x_rov_reg > 15) = NaN;
        [~,idxPeak] = min(zClean);
        if ~isfinite(idxPeak) || idxPeak <= 150 || ...
                idxPeak+150 > numel(z)
            continue
        end
        [N,edges] = histcounts( ...
            z(idxPeak-150:idxPeak-30),'BinWidth',0.2);
        if isempty(N) || all(N==0)
            continue
        end
        [~,ix] = max(N);
        hLeft = max(min(edges(ix),-0.5),-3.0);
        [N,edges] = histcounts( ...
            z(idxPeak+30:idxPeak+150),'BinWidth',0.2);
        if isempty(N) || all(N==0)
            continue
        end
        [~,ix] = max(N);
        hRight = max(min(edges(ix),-0.5),-3.0);
        leftOffset = find( ...
            flip(z(idxPeak-150:idxPeak)) > hLeft-0.5,1,'first');
        rightOffset = find( ...
            z(idxPeak:idxPeak+150) > hRight-0.5,1,'first');
        if isempty(leftOffset) || isempty(rightOffset)
            continue
        end
        firstLeft = idxPeak-leftOffset;
        firstRight = idxPeak+rightOffset;
        if firstLeft <= 90 || firstRight+100 > numel(z)
            continue
        end
        leftWindow = flip(z(firstLeft-90:firstLeft));
        rightWindow = z(firstRight:firstRight+100);
        leftCandidates = [ ...
            find(diff(leftWindow) < 0,1,'first'), ...
            find(leftWindow > hLeft,1,'first')];
        rightCandidates = [ ...
            find(diff(rightWindow) < 0,1,'first'), ...
            find(rightWindow > hRight,1,'first')];
        leftCandidates = leftCandidates(isfinite(leftCandidates));
        rightCandidates = rightCandidates(isfinite(rightCandidates));
        if isempty(leftCandidates) || isempty(rightCandidates)
            continue
        end
        min_left_idx(j,i) = firstLeft-min(leftCandidates);
        min_right_idx(j,i) = firstRight+min(rightCandidates);
    end
end
keelLeftBySurvey = nan(size(min_left_idx));
keelRightBySurvey = nan(size(min_right_idx));
validLeft = isfinite(min_left_idx);
validRight = isfinite(min_right_idx);
keelLeftBySurvey(validLeft) = x_rov_reg(round(min_left_idx(validLeft)));
keelRightBySurvey(validRight) = x_rov_reg(round(min_right_idx(validRight)));
keelEdgeSmoothRows = 12;
mapKeelY = y_rov_reg(:);
mapKeelLeft = smooth( ...
    mean(keelLeftBySurvey,2,'omitnan'),keelEdgeSmoothRows);
mapKeelRight = smooth( ...
    mean(keelRightBySurvey,2,'omitnan'),keelEdgeSmoothRows);
% Sail edges using the same definition as the ridge-analysis script
%
% For every ALS row:
%   1. find the crest within x = -10..10 m;
%   2. find interpolated edge crossings at modal freeboard + 0.45 m;
%   3. retain only rows with crest above modal freeboard + 0.6 m
%      and actual crossings on both sides;
%   4. smooth the edge coordinates along y for display/intersections.
%
% Use the exact modal freeboards of the selected Figure 3 ALS scans.
% No interpolation or extrapolation is needed.
hModVisit = h_mod(visitIdx);
mapSailLeft = cell(nDate,1);
mapSailRight = cell(nDate,1);
mapSailY = cell(nDate,1);
for i = 1:nDate
    [mapSailY{i},mapSailLeft{i},mapSailRight{i}] = ...
        detectThresholdSailEdges( ...
            x_reg, ...
            y_reg, ...
            visitMap{i}, ...
            hModVisit(i), ...
            crestSearchLimits, ...
            crestThreshold, ...
            sailEdgeAboveMode, ...
            sailEdgeSmoothRows);
end
% Intersections of each Magnaprobe transect with the mapped sail and keel
% edges. The sail varies with survey date; the keel is fixed in time but
% varies spatially along the ridge, as in Figure 3.
sailLeft = nan(nDate,1);
sailRight = nan(nDate,1);
sailWidth = nan(nDate,1);
keelLeft = nan(nDate,1);
keelRight = nan(nDate,1);
keelWidth = nan(nDate,1);
for i = 1:nDate
    leftSailAtMP = interp1( ...
        mapSailY{i},mapSailLeft{i},Yqr{i},'linear',NaN);
    rightSailAtMP = interp1( ...
        mapSailY{i},mapSailRight{i},Yqr{i},'linear',NaN);
    sailLeft(i) = findTransectEdgeIntersection( ...
        Xqr{i},leftSailAtMP,'left');
    sailRight(i) = findTransectEdgeIntersection( ...
        Xqr{i},rightSailAtMP,'right');
    leftKeelAtMP = interp1( ...
        mapKeelY,mapKeelLeft,Yqr{i},'linear',NaN);
    rightKeelAtMP = interp1( ...
        mapKeelY,mapKeelRight,Yqr{i},'linear',NaN);
    keelLeft(i) = findTransectEdgeIntersection( ...
        Xqr{i},leftKeelAtMP,'left');
    keelRight(i) = findTransectEdgeIntersection( ...
        Xqr{i},rightKeelAtMP,'right');
    if any(~isfinite([sailLeft(i),sailRight(i)]))
        error('Magnaprobe transect does not intersect both sail edges for %s.', ...
            dateLabel{i})
    end
    if any(~isfinite([keelLeft(i),keelRight(i)]))
        error('Magnaprobe transect does not intersect both keel edges for %s.', ...
            dateLabel{i})
    end
    sailWidth(i) = sailRight(i)-sailLeft(i);
    keelWidth(i) = keelRight(i)-keelLeft(i);
end
% Two estimates, based on EXACTLY the same baseline and ALS samples:
% (1) Hydrostatic free-floating correction used in Figures 1 and 3:
%     max(deltaFreeboard,0)*rhoWater/(rhoWater-rhoSnow).
% (2) Load-derived uniform-displacement sensitivity estimate:
%     max(deltaFreeboard+S,0), where S is derived iteratively from
%     snow loading integrated over the local keel footprint.
% Both use the Mallett density for each ALS date.
snowHydro = cell(nDate,1);
snowRigid = cell(nDate,1);
rigidSink = nan(nDate,1);
for i = 1:nDate
    deltaFreeboard = fbVisit{i}-fbBaseline{i};
    snowHydro{i} = max(deltaFreeboard,0)*hydroFactor(i);
    keelMask = ...
        Xqr{i} >= keelLeft(i) & ...
        Xqr{i} <= keelRight(i) & ...
        isfinite(deltaFreeboard);
    if nnz(keelMask) < 3
        error('Too few points inside the keel footprint for %s.',dateLabel{i})
    end
    xKeel = Xqr{i}(keelMask);
    dfKeel = deltaFreeboard(keelMask);
    [xKeel,order] = sort(xKeel);
    dfKeel = dfKeel(order);
    [xUnique,~,group] = unique(xKeel);
    dfUnique = accumarray(group,dfKeel,[],@(v) median(v,'omitnan'));
    S = 0;
    tolerance = 1e-7;
    maxIterations = 1000;
    relaxation = 0.5;
    for iteration = 1:maxIterations
        snowUnique = max(0,dfUnique+S);
        snowArea = trapz(xUnique,snowUnique);
        Snew = alpha(i)*snowArea/keelWidth(i);
        Supdated = relaxation*Snew+(1-relaxation)*S;
        if abs(Supdated-S) < tolerance
            S = Supdated;
            break
        end
        S = Supdated;
    end
    if iteration == maxIterations
        warning('Rigid-ridge solution did not converge for %s.',dateLabel{i})
    end
    rigidSink(i) = S;
    snowRigid{i} = max(0,deltaFreeboard+S);
end
% Full 2-D maps. Display HYDROSTATIC estimates on top-row maps;
% plot both methods in the lower-row transect comparisons.
snowMap = cell(nDate,1);
for i = 1:nDate
    deltaMap = visitMap{i}-baselineMap;
    snowMap{i} = max(deltaMap,0)*hydroFactor(i);
end
% Validation metrics over identical date-dependent sail and fixed keel
% footprints. Both methods use the same finite MP/ALS sample locations.
% No snow-depth threshold is applied.
Date = strings(nDate,1);
% Store hydrostatic metrics separately without changing the original
% load-derived validation table structure.
hydroSail = cell(nDate,1);
hydroKeel = cell(nDate,1);
rigidSail = cell(nDate,1);
rigidKeel = cell(nDate,1);
NSail = nan(nDate,1);
SailCoverageLeft = nan(nDate,1);
SailCoverageRight = nan(nDate,1);
SailCoverageWidth = nan(nDate,1);
MeanMPSail = nan(nDate,1);
MeanALSSail = nan(nDate,1);
OffsetSail = nan(nDate,1);       % Magnaprobe minus ALS
BiasSail = nan(nDate,1);         % ALS minus Magnaprobe
MAESail = nan(nDate,1);
RMSESail = nan(nDate,1);
AreaMPSail = nan(nDate,1);
AreaALSSail = nan(nDate,1);
AreaRatioSail = nan(nDate,1);
PatternCorrelationSail = nan(nDate,1);
CenteredRMSESail = nan(nDate,1);
NormalizedCenteredRMSESail = nan(nDate,1);
NKeel = nan(nDate,1);
KeelCoverageLeft = nan(nDate,1);
KeelCoverageRight = nan(nDate,1);
KeelCoverageWidth = nan(nDate,1);
MeanMPKeel = nan(nDate,1);
MeanALSKeel = nan(nDate,1);
OffsetKeel = nan(nDate,1);       % Magnaprobe minus ALS
BiasKeel = nan(nDate,1);         % ALS minus Magnaprobe
MAEKeel = nan(nDate,1);
RMSEKeel = nan(nDate,1);
AreaMPKeel = nan(nDate,1);
AreaALSKeel = nan(nDate,1);
AreaRatioKeel = nan(nDate,1);
PatternCorrelationKeel = nan(nDate,1);
CenteredRMSEKeel = nan(nDate,1);
NormalizedCenteredRMSEKeel = nan(nDate,1);
for i = 1:nDate
    Date(i) = dateLabel{i};
    sailMetrics = calculateValidationMetrics( ...
        Xqr{i},sn{i},snowRigid{i},sailLeft(i),sailRight(i), ...
        sprintf('%s load-derived sail footprint',dateLabel{i}));
    keelMetrics = calculateValidationMetrics( ...
        Xqr{i},sn{i},snowRigid{i},keelLeft(i),keelRight(i), ...
        sprintf('%s load-derived keel footprint',dateLabel{i}));
    rigidSail{i} = sailMetrics;
    rigidKeel{i} = keelMetrics;
    hydroSail{i} = calculateValidationMetrics( ...
        Xqr{i},sn{i},snowHydro{i},sailLeft(i),sailRight(i), ...
        sprintf('%s hydrostatic sail footprint',dateLabel{i}));
    hydroKeel{i} = calculateValidationMetrics( ...
        Xqr{i},sn{i},snowHydro{i},keelLeft(i),keelRight(i), ...
        sprintf('%s hydrostatic keel footprint',dateLabel{i}));
        % Reference crest from the baseline ALS profile
    crestMask = Xqr{i} >= crestSearchLimits(1) & ...
                Xqr{i} <= crestSearchLimits(2) & ...
                isfinite(fbBaseline{i});

    xCandidates = Xqr{i}(crestMask);
    fbCandidates = fbBaseline{i}(crestMask);

    assert(~isempty(xCandidates), ...
        'No reference crest found for %s',dateLabel{i});

    [~,ic] = max(fbCandidates);
    crestX = xCandidates(ic);

    windowMetrics{i} = calculateValidationMetrics( ...
        Xqr{i},sn{i},snowHydro{i},crestX-15,crestX+15, ...
        sprintf('%s +/-15 m footprint',dateLabel{i}));
    % The comparison is only like-for-like if valid sample counts match.
    assert(hydroSail{i}.N == sailMetrics.N && hydroKeel{i}.N == keelMetrics.N, ...
        'Different samples were used for hydrostatic and load-derived metrics.');
    NSail(i) = sailMetrics.N;
    SailCoverageLeft(i) = sailMetrics.coverageLeft;
    SailCoverageRight(i) = sailMetrics.coverageRight;
    SailCoverageWidth(i) = sailMetrics.coverageWidth;
    MeanMPSail(i) = sailMetrics.meanMP;
    MeanALSSail(i) = sailMetrics.meanALS;
    OffsetSail(i) = sailMetrics.offset;
    BiasSail(i) = sailMetrics.bias;
    MAESail(i) = sailMetrics.mae;
    RMSESail(i) = sailMetrics.rmse;
    AreaMPSail(i) = sailMetrics.areaMP;
    AreaALSSail(i) = sailMetrics.areaALS;
    AreaRatioSail(i) = sailMetrics.areaRatio;
    PatternCorrelationSail(i) = sailMetrics.patternCorrelation;
    CenteredRMSESail(i) = sailMetrics.centeredRMSE;
    NormalizedCenteredRMSESail(i) = sailMetrics.normalizedCenteredRMSE;
    NKeel(i) = keelMetrics.N;
    KeelCoverageLeft(i) = keelMetrics.coverageLeft;
    KeelCoverageRight(i) = keelMetrics.coverageRight;
    KeelCoverageWidth(i) = keelMetrics.coverageWidth;
    MeanMPKeel(i) = keelMetrics.meanMP;
    MeanALSKeel(i) = keelMetrics.meanALS;
    OffsetKeel(i) = keelMetrics.offset;
    BiasKeel(i) = keelMetrics.bias;
    MAEKeel(i) = keelMetrics.mae;
    RMSEKeel(i) = keelMetrics.rmse;
    AreaMPKeel(i) = keelMetrics.areaMP;
    AreaALSKeel(i) = keelMetrics.areaALS;
    AreaRatioKeel(i) = keelMetrics.areaRatio;
    PatternCorrelationKeel(i) = keelMetrics.patternCorrelation;
    CenteredRMSEKeel(i) = keelMetrics.centeredRMSE;
    NormalizedCenteredRMSEKeel(i) = keelMetrics.normalizedCenteredRMSE;
end
fprintf('\nHYDROSTATIC ALS VS MAGNAPROBE VALIDATION\n');
fprintf('---------------------------------------------------------------\n');
fprintf('%-9s %-9s %7s %8s %10s\n', ...
    'Date','Footprint','N','r','Bias (cm)');

for i = 1:nDate
    fprintf('%-9s %-9s %7d %8.2f %+10.1f\n', ...
        dateLabel{i},'Sail',hydroSail{i}.N, ...
        hydroSail{i}.patternCorrelation,100*hydroSail{i}.bias);

    fprintf('%-9s %-9s %7d %8.2f %+10.1f\n', ...
        dateLabel{i},'+/-15 m',windowMetrics{i}.N, ...
        windowMetrics{i}.patternCorrelation,100*windowMetrics{i}.bias);
end
sailValidationTable = table( ...
    Date, ...
    NSail, ...
    sailLeft, ...
    sailRight, ...
    sailWidth, ...
    SailCoverageLeft, ...
    SailCoverageRight, ...
    SailCoverageWidth, ...
    MeanMPSail, ...
    MeanALSSail, ...
    OffsetSail, ...
    BiasSail, ...
    MAESail, ...
    RMSESail, ...
    AreaMPSail, ...
    AreaALSSail, ...
    AreaRatioSail, ...
    PatternCorrelationSail, ...
    CenteredRMSESail, ...
    NormalizedCenteredRMSESail, ...
    rigidSink);
keelValidationTable = table( ...
    Date, ...
    NKeel, ...
    keelLeft, ...
    keelRight, ...
    keelWidth, ...
    KeelCoverageLeft, ...
    KeelCoverageRight, ...
    KeelCoverageWidth, ...
    MeanMPKeel, ...
    MeanALSKeel, ...
    OffsetKeel, ...
    BiasKeel, ...
    MAEKeel, ...
    RMSEKeel, ...
    AreaMPKeel, ...
    AreaALSKeel, ...
    AreaRatioKeel, ...
    PatternCorrelationKeel, ...
    CenteredRMSEKeel, ...
    NormalizedCenteredRMSEKeel, ...
    rigidSink, ...
    'VariableNames',{ ...
    'Date','NKeel','keelLeft','keelRight','keelWidth', ...
    'KeelCoverageLeft','KeelCoverageRight','KeelCoverageWidth', ...
    'MeanMPKeel','MeanALSKeel','OffsetKeel','BiasKeel', ...
    'MAEKeel','RMSEKeel','AreaMPKeel','AreaALSKeel', ...
    'AreaRatioKeel','PatternCorrelationKeel','CenteredRMSEKeel', ...
    'NormalizedCenteredRMSEKeel','rigidSink'});
% Concise paired comparison for both methods and both regions.
nRows = 4*nDate;
compDate = strings(nRows,1);
compMethod = strings(nRows,1);
compRegion = strings(nRows,1);
compN = nan(nRows,1);
compMP = nan(nRows,1);
compALS = nan(nRows,1);
compOffset = nan(nRows,1);
compR = nan(nRows,1);
compRMSE = nan(nRows,1);
compMAE = nan(nRows,1);
row = 0;
methodNames = {'Hydrostatic','Load-derived'};
regions = {'Sail','Keel'};
for i = 1:nDate
    for m = 1:2
        if m == 1
            regionMetrics = {hydroSail{i},hydroKeel{i}};
        else
            regionMetrics = {rigidSail{i},rigidKeel{i}};
        end
        for k = 1:2
            q = regionMetrics{k};
            row = row+1;
            compDate(row) = string(dateLabel{i});
            compMethod(row) = string(methodNames{m});
            compRegion(row) = string(regions{k});
            compN(row) = q.N;
            compMP(row) = q.meanMP;
            compALS(row) = q.meanALS;
            compOffset(row) = q.offset;
            compR(row) = q.patternCorrelation;
            compRMSE(row) = q.rmse;
            compMAE(row) = q.mae;
        end
    end
end
comparisonTable = table(compDate,compMethod,compRegion,compN,compMP, ...
    compALS,compOffset,compR,compRMSE,compMAE, ...
    'VariableNames',{'Date','Method','Region','N','MP_m','ALS_m', ...
                     'MPminusALS_m','r','RMSE_m','MAE_m'});
fprintf('\nLOAD-DERIVED SINKING BY DATE (m):\n');
for i = 1:nDate
    fprintf('  %s: %.3f m\n',dateLabel{i},rigidSink(i));
end
% Optional table export
% writetable(sailValidationTable,fullfile( ...
%     figureDir,'FR1_validation_sail_footprint.csv'))
% writetable(keelValidationTable,fullfile( ...
%     figureDir,'FR1_validation_keel_footprint.csv'))
% Plot: 2 x 3 validation figure
fig = figure( ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'Color','w', ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl = tiledlayout(fig,2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');
axMap = gobjects(nDate,1);
axProfile = gobjects(nDate,1);
for i = 1:nDate
    % -------------------------------------------------------------
    % Top row: HYDROSTATIC ALS accumulation map with Magnaprobe observations
    % -------------------------------------------------------------
    axMap(i) = nexttile(tl,i);
mapLevels = linspace( ...
    accumulationColourLimits(1), ...
    accumulationColourLimits(2), ...
    50);
contourf( ...
    axMap(i), ...
    x_reg, ...
    y_reg, ...
    snowMap{i}, ...
    mapLevels, ...
    'LineStyle','none')
    hold(axMap(i),'on')
    box(axMap(i),'on')
% Black outline beneath the coloured Magnaprobe observations
scatter( ...
    axMap(i), ...
    Xqr{i}, ...
    Yqr{i}, ...
    24, ...
    'k', ...
    'filled', ...
    'HandleVisibility','off')
% Magnaprobe snow depth, using the same colour scale as the ALS map
hMPMap = scatter( ...
    axMap(i), ...
    Xqr{i}, ...
    Yqr{i}, ...
    15, ...
    sn{i}, ...
    'filled', ...
    'HandleVisibility','off');
% Mode + 0.45 m sail boundaries across the mapped ALS coverage
plot( ...
    axMap(i), ...
    mapSailLeft{i}, ...
    mapSailY{i}, ...
    '--', ...
    'Color',sailEdgeColour, ...
    'LineWidth',0.9, ...
    'HandleVisibility','off')
plot( ...
    axMap(i), ...
    mapSailRight{i}, ...
    mapSailY{i}, ...
    '--', ...
    'Color',sailEdgeColour, ...
    'LineWidth',0.9, ...
    'HandleVisibility','off')
% Spatially varying mean keel edges, as in Figure 3
plot(axMap(i),mapKeelLeft,mapKeelY,':', ...
    'Color',[0.65 0.65 0.65], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
plot(axMap(i),mapKeelRight,mapKeelY,':', ...
    'Color',[0.65 0.65 0.65], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off')
xlim(axMap(i),profileXLimits)
ylim(axMap(i),commonYLimits)
yticks(axMap(i),commonYLimits(1):4:commonYLimits(2))
    clim(axMap(i),accumulationColourLimits)
    colormap(axMap(i),accumulationColormap)
    title( ...
        axMap(i), ...
        sprintf('%s Magnaprobe / %s ALS',dateLabel{i},alsDateLabel{i}), ...
        'FontSize',sty.title, ...
        'FontWeight','normal')
    if i == 1
    hLegendPoint = scatter( ...
        axMap(i), ...
        NaN, ...
        NaN, ...
        15, ...
        0.7, ...
        'filled', ...
        'MarkerEdgeColor','k');
lgd = legend( ...
    axMap(i), ...
    hLegendPoint, ...
    'Magnaprobe snow depth', ...
    'Location','southwest', ...
    'Box','on', ...
    'FontSize',sty.mapLegend ...
    );
lgd.ItemTokenSize = [6 6];
end
    xlabel(axMap(i),'x (m)')
    if i == 1
        ylabel(axMap(i),'y (m)')
    else
        set(axMap(i),'YTickLabel',[])
    end
    set(axMap(i),'FontSize',sty.tick)
    % -------------------------------------------------------------
    % Bottom row: Magnaprobe snow depth vs hydrostatic ALS accumulation
    % -------------------------------------------------------------
    axProfile(i) = nexttile(tl,3+i);
    hold(axProfile(i),'on')
    box(axProfile(i),'on')
    hMP = plot( ...
        axProfile(i), ...
        Xqr{i}, ...
        sn{i}, ...
        'Color',cMP, ...
        'LineWidth',1.3);
    hHydro = plot( ...
        axProfile(i), ...
        Xqr{i}, ...
        snowHydro{i}, ...
        'Color',cHydro, ...
        'LineStyle','--', ...
        'LineWidth',1.4);
    % Mode + 0.45 m sail boundaries
    xline( ...
        axProfile(i), ...
        sailLeft(i), ...
        '--', ...
        'Color',sailEdgeColour, ...
        'LineWidth',0.9, ...
        'HandleVisibility','off')
    xline( ...
        axProfile(i), ...
        sailRight(i), ...
        '--', ...
        'Color',sailEdgeColour, ...
        'LineWidth',0.9, ...
        'HandleVisibility','off')
    % Fixed keel-footprint boundaries used for the second comparison
    xline( ...
        axProfile(i), ...
        keelLeft(i), ...
        ':', ...
        'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.8, ...
        'HandleVisibility','off')
    xline( ...
        axProfile(i), ...
        keelRight(i), ...
        ':', ...
        'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.8, ...
        'HandleVisibility','off')
    yline( ...
        axProfile(i), ...
        0, ...
        ':', ...
        'Color',[0.70 0.70 0.70], ...
        'HandleVisibility','off')
    xlim(axProfile(i),profileXLimits)
    ylim(axProfile(i),profileYLimits)
    xticks(axProfile(i),-20:10:20)
    yticks(axProfile(i),0:0.5:2)
    xlabel(axProfile(i),'x (m)')
    if i == 1
        ylabel(axProfile(i),'Snow depth / accumulation (m)')
    else
        set(axProfile(i),'YTickLabel',[])
    end
% Primary validation statistics: hydrostatic correction,
% evaluated within the sail footprint.
% Keel and load-derived results remain in comparisonTable.
metricText = sprintf('r = %.2f\nRMSE = %.2f m\nBias = %+.2f m', ...
    hydroSail{i}.patternCorrelation, ...
    hydroSail{i}.rmse, ...
    hydroSail{i}.bias);
text(axProfile(i),0.03,0.97,metricText, ...
    'Units','normalized', ...
    'HorizontalAlignment','left', ...
    'VerticalAlignment','top', ...
    'FontSize',sty.annotation, ...
    'BackgroundColor','w', ...
    'Margin',1);
    if i == 1
lgProfile = legend(axProfile(i), ...
    [hMP hHydro], ...
    {'Magnaprobe snow depth', ...
     'ALS snow accumulation'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',sty.legend);
        lgProfile = legend(axProfile(i));
        lgProfile.ItemTokenSize = [20 8];
    end
    set(axProfile(i),'FontSize',sty.tick)
end
% Attach the colourbar only to the upper-right panel
cb = colorbar(axMap(3), ...
    'Location','eastoutside');
ylabel( ...
    cb, ...
    'Snow depth / accumulation (m)', ...
    'FontSize',sty.label)
cb.FontSize = sty.colorbar;
% Explicit axis fonts, independent of automatic label multipliers.
for hAx = [reshape(axMap,1,[]) reshape(axProfile,1,[])]
    hAx.FontUnits = 'points';
    hAx.FontName = sty.fontName;
    hAx.FontSize = sty.tick;
    hAx.XLabel.FontSize = sty.label;
    hAx.YLabel.FontSize = sty.label;
    hAx.Title.FontSize = sty.title;
end
% Panel labels outside the axes
axesList = [ ...
    axMap(1) ...
    axMap(2) ...
    axMap(3) ...
    axProfile(1) ...
    axProfile(2) ...
    axProfile(3)];
panelLabels = { ...
    '(a)','(b)','(c)', ...
    '(d)','(e)','(f)'};
for k = 1:numel(axesList)
    text( ...
        axesList(k), ...
        -0.11, ...
        1.06, ...
        panelLabels{k}, ...
        'Units','normalized', ...
        'FontSize',sty.panel, ...
        'FontWeight','normal', ...
        'Clipping','off')
end
outputFigure = fullfile( ...
    figureDir, ...
    'Fig4_Validation.png');
exportgraphics( ...
    fig, ...
    outputFigure, ...
    'Resolution',sty.dpi)
% fprintf('\nSaved validation table to:\n%s\n',outputTable)
fprintf('\nSaved validation figure to:\n%s\n',outputFigure)
end % c06_figure3

function metrics = calculateValidationMetrics( ...
    xInput,mpInput,alsInput,leftBoundary,rightBoundary,regionLabel)
% Calculate profile statistics over a specified cross-ridge footprint.
% Metrics use only common finite Magnaprobe and ALS values within the
% footprint. Repeated x coordinates are represented by their median value.
mask = ...
    xInput >= leftBoundary & ...
    xInput <= rightBoundary & ...
    isfinite(xInput) & ...
    isfinite(mpInput) & ...
    isfinite(alsInput);
x = xInput(mask);
mp = mpInput(mask);
als = alsInput(mask);
if numel(x) < 3
    error('Too few common points within %s.',regionLabel)
end
[x,order] = sort(x);
mp = mp(order);
als = als(order);
[xUnique,~,group] = unique(x);
mpUnique = accumarray(group,mp,[],@(v) median(v,'omitnan'));
alsUnique = accumarray(group,als,[],@(v) median(v,'omitnan'));
if numel(xUnique) < 3
    error('Too few unique x coordinates within %s.',regionLabel)
end
coverageWidth = xUnique(end)-xUnique(1);
if coverageWidth <= 0
    error('Non-positive sampled width within %s.',regionLabel)
end
residual = alsUnique-mpUnique;
areaMP = trapz(xUnique,mpUnique);
areaALS = trapz(xUnique,alsUnique);
meanMP = areaMP/coverageWidth;
meanALS = areaALS/coverageWidth;
mpAnomaly = mpUnique-mean(mpUnique,'omitnan');
alsAnomaly = alsUnique-mean(alsUnique,'omitnan');
validPattern = isfinite(mpAnomaly) & isfinite(alsAnomaly);
if nnz(validPattern) >= 3
    patternCorrelation = corr( ...
        mpAnomaly(validPattern), ...
        alsAnomaly(validPattern), ...
        'Rows','complete');
else
    patternCorrelation = NaN;
end
centeredResidual = alsAnomaly-mpAnomaly;
centeredRMSE = sqrt(mean(centeredResidual.^2,'omitnan'));
mpStandardDeviation = std(mpUnique,0,'omitnan');
if mpStandardDeviation > 0
    normalizedCenteredRMSE = centeredRMSE/mpStandardDeviation;
else
    normalizedCenteredRMSE = NaN;
end
metrics.N = numel(xUnique);
metrics.coverageLeft = xUnique(1);
metrics.coverageRight = xUnique(end);
metrics.coverageWidth = coverageWidth;
metrics.meanMP = meanMP;
metrics.meanALS = meanALS;
metrics.offset = mean(mpUnique-alsUnique,'omitnan');
metrics.bias = mean(residual,'omitnan');
metrics.mae = mean(abs(residual),'omitnan');
metrics.rmse = sqrt(mean(residual.^2,'omitnan'));
metrics.areaMP = areaMP;
metrics.areaALS = areaALS;
metrics.areaRatio = areaALS/areaMP;
metrics.patternCorrelation = patternCorrelation;
metrics.centeredRMSE = centeredRMSE;
metrics.normalizedCenteredRMSE = normalizedCenteredRMSE;
end
function [yEdge,xLeft,xRight] = detectThresholdSailEdges( ...
    xGrid,yGrid,freeboardMap,modalFreeboard,crestSearchLimits, ...
    crestThreshold,sailEdgeAboveMode,smoothRows)
% Figure 3 sail boundary algorithm: find the connected crest within +/-10 m,
% then interpolate first left/right crossings of modal freeboard + 0.45 m.
[nY,nX] = size(freeboardMap);
xLeft = nan(nY,1);
xRight = nan(nY,1);
xGrid = xGrid(:)';
crestMask = xGrid >= crestSearchLimits(1) & ...
            xGrid <= crestSearchLimits(2);
edgeThreshold = modalFreeboard+sailEdgeAboveMode;
for j = 1:nY
    rowData = freeboardMap(j,:);
    maskedData = rowData;
    maskedData(~crestMask | ~isfinite(maskedData)) = -Inf;
    [maxValue,indexPeak] = max(maskedData);
    if ~isfinite(maxValue) || maxValue <= modalFreeboard+crestThreshold ...
            || maxValue <= edgeThreshold
        continue
    end
    idxL = indexPeak;
    while idxL > 1 && isfinite(rowData(idxL-1)) && ...
            rowData(idxL-1) > edgeThreshold
        idxL = idxL-1;
    end
    idxR = indexPeak;
    while idxR < nX && isfinite(rowData(idxR+1)) && ...
            rowData(idxR+1) > edgeThreshold
        idxR = idxR+1;
    end
    % Do not treat grid bounds or missing samples as valid crossings.
    if idxL <= 1 || idxR >= nX || ...
            ~isfinite(rowData(idxL-1)) || ...
            ~isfinite(rowData(idxR+1)) || ...
            rowData(idxL-1) > edgeThreshold || ...
            rowData(idxR+1) > edgeThreshold
        continue
    end
    % Interpolate crossing coordinates, matching the Figure 3 detector.
    xL = xGrid(idxL-1) + ...
        (edgeThreshold-rowData(idxL-1))* ...
        (xGrid(idxL)-xGrid(idxL-1))/ ...
        (rowData(idxL)-rowData(idxL-1));
    xR = xGrid(idxR) + ...
        (edgeThreshold-rowData(idxR))* ...
        (xGrid(idxR+1)-xGrid(idxR))/ ...
        (rowData(idxR+1)-rowData(idxR));
    xLeft(j) = xL;
    xRight(j) = xR;
end
% Smooth valid edge coordinates for drawing/intersecting the transects.
validLeft = isfinite(xLeft);
validRight = isfinite(xRight);
xLeft = smooth(xLeft,smoothRows);
xRight = smooth(xRight,smoothRows);
xLeft(~validLeft) = NaN;
xRight(~validRight) = NaN;
yEdge = yGrid(:);
end
function xIntersection = findTransectEdgeIntersection( ...
    xTransect,xEdgeAlongTransect,side)
% Find where the Magnaprobe transect crosses a mapped sail-edge curve.
valid = isfinite(xTransect) & isfinite(xEdgeAlongTransect);
x = xTransect(valid);
difference = x-xEdgeAlongTransect(valid);
if numel(x) < 2
    xIntersection = NaN;
    return
end
[x,order] = sort(x);
difference = difference(order);
crossing = find( ...
    difference(1:end-1).*difference(2:end) <= 0);
if isempty(crossing)
    warning('No true %s boundary crossing; using closest transect sample.',side)
    [~,indexClosest] = min(abs(difference));
    xIntersection = x(indexClosest);
    return
end
if strcmpi(side,'left')
    index = crossing(1);
else
    index = crossing(end);
end
x1 = x(index);
x2 = x(index+1);
d1 = difference(index);
d2 = difference(index+1);
if d2 ~= d1
    xIntersection = x1-d1*(x2-x1)/(d2-d1);
else
    xIntersection = mean([x1 x2]);
end
end
