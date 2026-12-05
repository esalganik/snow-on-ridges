function [T,S] = diagnostic_magnaprobe_als_bias()
% Save in repository diagnostics/; run diagnostic_magnaprobe_als_bias.
% Recomputes hydrostatic, uncorrected ALS minus absolute Magnaprobe depth.
% No changes to original scripts, inputs, figures or caches.
% Primary: 11 published visits, equal weight per visit. Two QC-excluded
% Allie visits reported separately and in sensitivity including all 13.
% Sail and fixed 30 m masks are kept separate. Repeated coordinates
% represented by medians as in c06_figure3. Original figure bias retained
% separately because Figure A3 uses independent footprint means.
% Computation adapted from c06_figure3.m and
% diagnostic_figA3_initial_snow_offset.m from the supplied archive.
root=fileparts(fileparts(mfilename('fullpath')));
T=[fort_metrics(root);allies_metrics(root)];
T=sortrows(T,{'Ridge','MPDate','Line'});
disp(T);
S=table();
groups={T.Included,T.Included & T.Ridge=="Fort", ...
    T.Included & T.Ridge=="Allies",~T.Included,true(height(T),1)};
names=["Published visits","Fort published","Allies published","QC excluded","All visits"];
domains=["Sail","Window"];
for k=1:numel(groups)
    for j=1:2
        if j==1,b=T.SailBias_cm(groups{k});else,b=T.WindowBias_cm(groups{k});end
        b=b(isfinite(b));
        if isempty(b),continue;end
        row=table(names(k),domains(j),numel(b),mean(b),std(b),median(b), ...
            min(b),max(b),mean(abs(b)), ...
            'VariableNames',{'Group','Domain','N_visits','Mean_cm','SD_cm','Median_cm','Min_cm','Max_cm','MeanAbsBias_cm'});
        S=[S;row];
    end
end
fprintf('\nSigned bias across transect visits (ALS minus Magnaprobe, cm):\n');
disp(S);
fprintf('SD is sample SD between visit means, not point-level RMSE.\n');
fprintf('Repeated visits are not independent; only two ridges sampled.\n');
fprintf('Bias includes initial snow and other methodological differences.\n');
end

function T = fort_metrics(root)
% Figure 4: Magnaprobe validation using aligned ALS and ROV observations.

alsFile = fullfile(root,'processed','r1_als_aligned_rebuilt.mat');
rovFile = fullfile(root,'processed','r1_rov_registered_rebuilt.mat');
assert(isfile(alsFile) && isfile(rovFile), ...
    'Processed ALS/ROV missing. Run run_r1 first.');
A = load(alsFile,'fb_fr_aligned','t','h_mod','x_reg','y_reg');
V = load(rovFile,'d_fr_reg','x_rov_reg','y_rov_reg');
fb_fr_aligned=A.fb_fr_aligned; t=A.t; h_mod=A.h_mod;
x_reg=A.x_reg; y_reg=A.y_reg;
d_fr_reg=V.d_fr_reg; x_rov_reg=V.x_rov_reg; y_rov_reg=V.y_rov_reg;
clear A V
% The CSV folder lives inside the project, next to run_r1.m.
dataDir = fullfile(root,'data','Transect ridge');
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
fprintf('\nFigure 1 ALS data used for Magnaprobe validation:\n');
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
% in Figure 1. The keel footprint is fixed in time but varies along ridge.
% Same sail boundaries as Figure 1: search crest within +/-10 m,
% retain crests above (modal freeboard + 0.6 m), and interpolate
% crossings at (modal freeboard + 0.45 m) on both sides.
crestSearchLimits = [-10 10];
crestThreshold = 0.6;
sailEdgeAboveMode = 0.45;
sailEdgeSmoothRows = 5;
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
% Exactly the same aligned 0.5 m ALS maps as Figure 1.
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
% Spatially varying keel edges using the same ROV processing as Figure 1
% The mean edge position at each along-ridge coordinate is calculated from
% all valid ROV surveys and then smoothed along y.
t_ROV = datetime([ ...
    '31-Dec-2019';'07-Jan-2020';'14-Jan-2020';'21-Jan-2020'; ...
    '28-Jan-2020';'28-Jan-2020';'04-Feb-2020';'11-Feb-2020'; ...
    '18-Feb-2020';'25-Feb-2020']);
cor = [0 0.03 0.375 -0.1075 0.4 0.4 0.0375 -0.04 -0.1575 0.10];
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
% Use the exact modal freeboards of the selected Figure 1 ALS scans.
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
% varies spatially along the ridge, as in Figure 1.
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

T = table(repmat("Fort",nDate,1),repmat("FR1",nDate,1),mpDate(:),alsDate(:),true(nDate,1), ...
    cellfun(@(v)100*v.bias,hydroSail(:)),cellfun(@(v)100*v.bias,windowMetrics(:)), ...
    cellfun(@(v)v.N,hydroSail(:)),cellfun(@(v)v.N,windowMetrics(:)), ...
    cellfun(@(v)100*v.rmse,hydroSail(:)),cellfun(@(v)100*v.rmse,windowMetrics(:)), ...
    cellfun(@(v)100*v.bias,hydroSail(:)),cellfun(@(v)100*v.bias,windowMetrics(:)), ...
    'VariableNames',{'Ridge','Line','MPDate','ALSDate','Included','SailBias_cm','WindowBias_cm','SailN','WindowN','SailRMSE_cm','WindowRMSE_cm','OriginalSailBias_cm','OriginalWindowBias_cm'});
end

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
% Figure 1 sail boundary algorithm: find the connected crest within +/-10 m,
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
    % Interpolate crossing coordinates, matching the Figure 1 detector.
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
function T = allies_metrics(root)
refDate=datetime(2020,1,7);
work_dir=fullfile(root,'processed','allies_validation');
als_file=fullfile(work_dir,'MP01_final_colocation.mat');
mp_file=fullfile(work_dir,'allies_magnaprobe_prepared.mat');
mode_file=fullfile(root,'processed','ALS_whole_scan_modal_freeboard.mat');
assert(isfile(als_file)&&isfile(mp_file), ...
    'Missing prepared Allie''s Ridge ALS/MP MAT inputs.');
if ~isfile(mode_file)
    listing=dir(fullfile(root,'processed','*modal*.mat'));
    candidates={};
    for i=1:numel(listing)
        p=fullfile(listing(i).folder,listing(i).name);
        v=whos('-file',p);
        if all(ismember({'modal_freeboard','scan_times'},{v.name}))
            candidates{end+1}=p; %#ok<AGROW>
        end
    end
    assert(numel(candidates)==1,'Cannot uniquely identify modal freeboard MAT file');
    mode_file=candidates{1};
end
D=load(mp_file,'ref','icecs_anchor_xy','als_anchor_xy','rotation_deg','S_adjusted');
S=D.S_adjusted;
G=load(als_file,'x_ridge','y_ridge','scan_times','use_for_analysis');
MO=load(mode_file,'modal_freeboard','scan_times');
A=matfile(als_file);
xg=double(G.x_ridge(:)');yg=double(G.y_ridge(:));
times=G.scan_times(:);qc=logical(G.use_for_analysis(:));
i0=find(dateshift(times,'start','day')==refDate,1);
assert(~isempty(i0)&&qc(i0),'Missing QC 7 Jan reference ALS survey');
Zref=double(A.Zridge_aligned(:,:,i0));
ids={'A1','A2','A3'};
mp_dates=[datetime(2020,1,17),datetime(2020,1,31), ...
          datetime(2020,2,12),datetime(2020,2,28),datetime(2020,4,10)];
mp_along_offsets_m=[-12 -11 NaN -11 -12; ...
                     NaN NaN -10 -11 0; ...
                     NaN NaN -11 -11 -11];
cross_grid=(-45:0.5:45)';
profile_grid=(-30:0.5:30)';

T=table();
for k=1:numel(mp_dates)
    mdate=mp_dates(k);
    for j=1:numel(ids)
        si=find(strcmp({S.id},ids{j}) & [S.date]==mdate,1);
        if isempty(si),continue;end
        assert(isfinite(mp_along_offsets_m(j,k)),'Missing original MP offset');
        lag=days(times-mdate);
        eligible=find(lag>=-14 & lag<=15 & times>refDate);
        eq=eligible(qc(eligible));
        assert(~isempty(eq),'No eligible QC ALS for MP %s',datestr(mdate));
        preferred=eq(lag(eq)>=0 & lag(eq)<=7);
        if ~isempty(preferred)
            [~,ind]=min(lag(preferred));ix=preferred(ind);
        else
            [~,ind]=min(abs(lag(eq)));ix=eq(ind);
        end
        now_date=dateshift(times(ix),'start','day');
        im=find(dateshift(MO.scan_times(:),'start','day')==now_date,1);
        assert(~isempty(im),'Missing modal freeboard for %s',datestr(now_date));
        threshold=double(MO.modal_freeboard(im))+0.45;
        sy=year(times(ix));if month(times(ix))<8,sy=sy-1;end
        rho_s=239.78+0.35*days(times(ix)-datetime(sy,8,1));
        factor=1024/(1024-rho_s);
        Znow=double(A.Zridge_aligned(:,:,ix));
        pa=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            10,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        P=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            2,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        assert(isfinite(pa.crest_x)&&P.nsections>0,'Invalid profile for %s',ids{j});
        xmp=double(S(si).x_fixed(:))-D.icecs_anchor_xy(1) ...
            -pa.crest_x+mp_along_offsets_m(j,k);
        hmp=double(S(si).snow(:));
        ok=isfinite(xmp)&isfinite(hmp);xmp=xmp(ok);hmp=hmp(ok);
        [xmp,ii]=sort(xmp);hmp=hmp(ii);

        % Use identical matched-coordinate aggregation as Fort Ridge.
        [sb,sr,sn]=paired_metrics(xmp,hmp,P.x,P.snow,P.sail_bounds);
        [wb,wr,wn]=paired_metrics(xmp,hmp,P.x,P.snow,[-15 15]);
        sf=footprint_mean_bias_local(xmp,hmp,P.x,P.snow,P.sail_bounds);
        wf=footprint_mean_bias_local(xmp,hmp,P.x,P.snow,[-15 15]);
        included=~(strcmp(ids{j},'A2') && ...
            (mdate==datetime(2020,2,28)||mdate==datetime(2020,4,10)));
        row=table("Allies",string(ids{j}),mdate,now_date,included, ...
            100*sb,100*wb,sn,wn,100*sr,100*wr,100*sf,100*wf, ...
            'VariableNames',{'Ridge','Line','MPDate','ALSDate','Included','SailBias_cm','WindowBias_cm','SailN','WindowN','SailRMSE_cm','WindowRMSE_cm','OriginalSailBias_cm','OriginalWindowBias_cm'});
        T=[T;row];
    end
end
assert(height(T)==10 && nnz(T.Included)==8,'Unexpected Allie visit count.');
end

function [bias,rmse,n]=paired_metrics(x,mp,xals,als,bounds)
pred=interp1(xals,als,x,'linear',NaN);
ok=isfinite(x)&isfinite(mp)&isfinite(pred)&x>=bounds(1)&x<=bounds(2);
[xu,~,g]=unique(x(ok));
n=numel(xu);
assert(n>=3,'Too few unique matched points.');
m=accumarray(g,mp(ok),[],@median);
p=accumarray(g,pred(ok),[],@median);
d=p-m;
bias=mean(d);rmse=sqrt(mean(d.^2));
end

function bias=footprint_mean_bias_local(xmp,hmp,xals,hals,bounds)
% Exact Figure A3 footprint-mean-bias definition.
bias=NaN;
inmp=xmp>=bounds(1)&xmp<=bounds(2)&isfinite(hmp);
inals=xals>=bounds(1)&xals<=bounds(2)&isfinite(hals);
if nnz(inmp)>=3 && nnz(inals)>=3
    bias=mean(hals(inals))-mean(hmp(inmp));
end
end

function P=compute_one(id,D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
    halfwidth,step,shift_xy,search_region,sigma,maxjump,penalty, ...
    peak_search,min_fraction,factor,threshold)
P=struct('x',profile_grid,'snow',nan(size(profile_grid)), ...
    'fbnow',nan(size(profile_grid)),'sail_bounds',[NaN NaN], ...
    'crest_x',NaN,'nsections',0);
ir=find(strcmp({D.ref.id},id),1);
assert(~isempty(ir),'Missing transect %s',id);
icecs_x=cross_grid+D.icecs_anchor_xy(1);
icecs_y=interp1(D.ref(ir).x(:),D.ref(ir).y(:),icecs_x,'linear',NaN);
R=[cosd(D.rotation_deg) -sind(D.rotation_deg); ...
   sind(D.rotation_deg) cosd(D.rotation_deg)];
xy=R*([icecs_x';icecs_y']-D.icecs_anchor_xy(:));
xc=xy(1,:)'+D.als_anchor_xy(1)+shift_xy(1);
yc=xy(2,:)'+D.als_anchor_xy(2)+shift_xy(2);
tx=gradient(xc);ty=gradient(yc);tn=hypot(tx,ty);
nx=-ty./tn;ny=tx./tn;
nx(~isfinite(nx))=0;ny(~isfinite(ny))=0;
off=(-halfwidth:step:halfwidth);
ns=numel(off);np=numel(profile_grid);
W0=nan(numel(cross_grid),ns);W1=W0;
for b=1:ns
    xx=xc+off(b)*nx; yy=yc+off(b)*ny;
    W0(:,b)=interp2(xg,yg,Zref,xx,yy,'linear',NaN);
    W1(:,b)=interp2(xg,yg,Znow,xx,yy,'linear',NaN);
end
idx=find(cross_grid>=search_region(1)&cross_grid<=search_region(2));
ic0=track_continuous_crest(W0(idx,:),cross_grid(idx),sigma,maxjump,penalty);
ic1=track_continuous_crest(W1(idx,:),cross_grid(idx),sigma,maxjump,penalty);
p0=nan(np,ns);p1=p0;cx0=nan(1,ns);cx1=cx0;
for b=1:ns
    [p0(:,b),cx0(b)]=center_one(W0(:,b),ic0(b),idx,cross_grid,profile_grid,peak_search);
    [p1(:,b),cx1(b)]=center_one(W1(:,b),ic1(b),idx,cross_grid,profile_grid,peak_search);
end
valid=isfinite(cx0)&isfinite(cx1);
P.nsections=nnz(valid);
if P.nsections<max(1,ceil(ns*min_fraction)),return;end
f0=mean(p0(:,valid),2,'omitnan');
P.fbnow=mean(p1(:,valid),2,'omitnan');
P.snow=max(P.fbnow-f0,0)*factor;
P.crest_x=median(cx0(valid),'omitnan');
above=isfinite(P.fbnow)&P.fbnow>=threshold;
[~,i0]=min(abs(profile_grid));
if ~above(i0),return;end
il=i0;ir=i0;
while il>1 && above(il-1),il=il-1;end
while ir<np && above(ir+1),ir=ir+1;end
left=profile_grid(il);right=profile_grid(ir);
if il>1 && isfinite(P.fbnow(il-1)) && P.fbnow(il)~=P.fbnow(il-1)
    left=profile_grid(il-1)+(threshold-P.fbnow(il-1))* ...
        (profile_grid(il)-profile_grid(il-1))/(P.fbnow(il)-P.fbnow(il-1));
end
if ir<np && isfinite(P.fbnow(ir+1)) && P.fbnow(ir+1)~=P.fbnow(ir)
    right=profile_grid(ir)+(threshold-P.fbnow(ir))* ...
        (profile_grid(ir+1)-profile_grid(ir))/(P.fbnow(ir+1)-P.fbnow(ir));
end
P.sail_bounds=[left right];
end
function [pr,cx]=center_one(z,i,idx,cross_grid,profile_grid,peak_search)
pr=nan(size(profile_grid));cx=NaN;
if ~isfinite(i),return;end
anchor=idx(i);
cand=find(abs(cross_grid-cross_grid(anchor))<=peak_search & isfinite(z));
if isempty(cand),return;end
[~,k]=max(z(cand));cx=cross_grid(cand(k));
pr=interp1(cross_grid-cx,z,profile_grid,'linear',NaN);
end
function crest_idx=track_continuous_crest(Z,coord,smooth_sigma_px,max_jump_m,continuity_penalty)
[ncoord,nsec]=size(Z);
crest_idx=nan(1,nsec);
if ncoord<2 || ~any(isfinite(Z(:))),return;end
step=abs(coord(2)-coord(1));
maxjump=max(1,round(max_jump_m/step));
valid=isfinite(Z);
fill=median(Z(valid));
Zfilled=Z;Zfilled(~valid)=fill;
Zs=imgaussfilt(Zfilled,smooth_sigma_px);
Zs(~valid)=-Inf;
score=-Inf(ncoord,nsec);
previous=zeros(ncoord,nsec,'uint16');
score(:,1)=Zs(:,1);
for j=2:nsec
    for i=1:ncoord
        if ~isfinite(Zs(i,j)),continue;end
        lo=max(1,i-maxjump);hi=min(ncoord,i+maxjump);
        candidates=(lo:hi)';
        candidate=score(candidates,j-1)-continuity_penalty*(abs(candidates-i)*step).^2;
        [best,kk]=max(candidate);
        if isfinite(best)
            score(i,j)=Zs(i,j)+best;
            previous(i,j)=uint16(candidates(kk));
        end
    end
end
[best,ii]=max(score(:,nsec));
if ~isfinite(best),return;end
crest_idx(nsec)=ii;
for j=nsec:-1:2
    prev=previous(crest_idx(j),j);
    if prev==0,break;end
    crest_idx(j-1)=double(prev);
end
end
