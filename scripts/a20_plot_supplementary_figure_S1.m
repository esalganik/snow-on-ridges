
% ========================================================================
% A20 - FIGURE S1: SNOW ACCUMULATION WINDOW SENSITIVITY
%
% (a) Ridge-balanced LORO predictive performance
% (b) Median ridge-mean accumulation within window
% (c) Median integrated accumulation per metre ridge length
% (d) Median positive accumulation fraction within 60 m
%
% Uses ONLY reproduced repository inputs:
%   A06: processed/ridge_statistics/R*_statistics.mat
%   A10: processed/ridge_width_corrected.mat
%
% The original ridge-balanced LORO method is preserved.
% The original 30 m accumulation is independently checked.
%
% OUTPUT:
%   figures/FigS1_window.png
%
% ========================================================================

clear; close all;


% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.06866;
sty.height       = 7.202;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Arial';
sty.tick         = 9;
sty.label        = 10;
sty.title        = 10;
sty.legend       = 9;
sty.panel        = 10;
sty.annotation   = 9;

% ========================================================================
% 1. PATHS
% ========================================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile( ...
    projectDir,'processed','ridge_width_corrected.mat');

dataDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

figureDir = fullfile(projectDir,'figures');

outputFile = fullfile(figureDir,'FigS1_window.png');

assert(isfile(inputFile), ...
    'Missing reproduced A10 dataset: %s',inputFile);

assert(isfolder(dataDir), ...
    'Missing reproduced A06 ridge statistics: %s',dataDir);

if ~isfolder(figureDir)
    mkdir(figureDir);
end

% ========================================================================
% 2. ANALYSIS PARAMETERS
% ========================================================================

fixedWidths = [6 8 10 12 15 20 25 30 40 60];

selectedWidth = 30;
referenceWidth = 60;

heightThreshold = 1.0;

dx = 0.5;

x = (-referenceWidth/2+dx/2):dx: ...
    (referenceWidth/2-dx/2);

maxInterpolationGap = 1.1;

seasonStart = datetime(2019,10,1);

% ========================================================================
% 3. FIGURE STYLE
% ========================================================================

fontName = sty.fontName;

tickFontSize = sty.tick;
axisLabelSize = sty.label;
titleFontSize = sty.title;
legendFontSize = sty.legend;
panelLetterSize = sty.panel;

plotLineWidth = 1.6;
markerSize = 4.5;

colorLowFYI  = [0.20 0.48 0.73];
colorHighFYI = [0.82 0.40 0.23];
colorSYI     = [0.32 0.57 0.40];

colorAll = [0.12 0.12 0.12];
colorSelected = [0.48 0.48 0.48];

groupColors = [ ...
    colorLowFYI
    colorHighFYI
    colorSYI];

groupMarkers = {'o','s','^'};

% ========================================================================
% 4. LOAD A10 OBSERVATIONS
% ========================================================================

A = load(inputFile,'CorrectedObservations');

assert(isfield(A,'CorrectedObservations'), ...
    'Missing CorrectedObservations in A10.');

T = A.CorrectedObservations;

clear A

required = { ...
    'RidgeID','ScanIndex','IceType', ...
    'Snow30_cm','WH_min','QCpass'};

assert(istable(T) && ...
    all(ismember(required,T.Properties.VariableNames)), ...
    'A10 table is missing required variables.');

% ------------------------------------------------------------
% Read observation dates from DateNum or Date.
% ------------------------------------------------------------

if ismember('DateNum',T.Properties.VariableNames)

    dateValues = T.DateNum;

elseif ismember('Date',T.Properties.VariableNames)

    dateValues = T.Date;

else

    error('A10 table lacks DateNum or Date.');

end

if isdatetime(dateValues)

    observationDates = dateValues;

else

    observationDates = datetime( ...
        double(dateValues),'ConvertFrom','datenum');

end

T.ObservationDate = dateshift( ...
    observationDates,'start','day');

% ------------------------------------------------------------
% Support numeric RidgeID or text labels such as "R23".
% ------------------------------------------------------------

if isnumeric(T.RidgeID)

    ridgeNumber = double(T.RidgeID(:));

else

    ridText = strtrim(string(T.RidgeID(:)));

    ridText = regexprep(ridText,'^[Rr]','');

    ridgeNumber = str2double(ridText);

end

assert(all(isfinite(ridgeNumber) & ...
    ridgeNumber==fix(ridgeNumber)), ...
    'Invalid ridge IDs in A10.');

T.RidgeNumber = ridgeNumber;

% ------------------------------------------------------------
% Quality-controlled observations
% ------------------------------------------------------------

T = T(logical(T.QCpass),:);

T = sortrows(T,{'RidgeNumber','ScanIndex'});

N = height(T);

RID = double(T.RidgeNumber(:));

DATE = T.ObservationDate(:);

ICE = upper(strtrim(string(T.IceType(:))));

WH = double(T.WH_min(:));

SNOW30 = double(T.Snow30_cm(:));

SEASON = days(DATE-seasonStart)/100;

assert(all(isfinite(RID) & ...
    isfinite(WH) & WH>0 & ...
    isfinite(SNOW30) & ...
    isfinite(SEASON)), ...
    'Invalid A10 observations.');

assert(all(ismember(ICE,["FYI","SYI"])), ...
    'Unexpected ice type in A10.');

ridgeIDs = unique(RID);

nRidges = numel(ridgeIDs);
nW = numel(fixedWidths);

assert(N==385, ...
    'Expected 385 QC observations; found %d.',N);

assert(nRidges==43, ...
    'Expected 43 tracked ridges; found %d.',nRidges);

fprintf('\n====================================================\n');
fprintf('A20 - FIGURE S2: WINDOW SENSITIVITY\n');
fprintf('====================================================\n');

fprintf('Observations: %d\n',N);
fprintf('Ridges:       %d\n',nRidges);
fprintf('Window widths: %s m\n',mat2str(fixedWidths));

% ========================================================================
% 5. RECONSTRUCT ACCUMULATION AND INITIAL SAIL HEIGHT
% ========================================================================

MEAN = nan(N,nW);

VOL = nan(N,nW);

AGE = nan(N,1);

initialHeight = nan(nRidges,1);

ridgeIceType = strings(nRidges,1);

for ri = 1:nRidges

    rid = ridgeIDs(ri);

    rows = find(RID==rid);

    f = fullfile(dataDir, ...
        sprintf('R%d_statistics.mat',rid));

    assert(isfile(f), ...
        'Missing A06 statistics for R%d.',rid);

    S = load(f, ...
        'hydro_profile', ...
        'scan_times', ...
        'ref_idx', ...
        'profile_limits', ...
        'mean_crest_height', ...
        'modal_freeboard');

    requiredS = { ...
        'hydro_profile', ...
        'scan_times', ...
        'ref_idx', ...
        'profile_limits', ...
        'mean_crest_height', ...
        'modal_freeboard'};

    assert(all(isfield(S,requiredS)), ...
        'Missing A06 fields for R%d.',rid);

    ref = double(S.ref_idx);

    assert(isscalar(ref) && isfinite(ref) && ...
        ref==floor(ref) && ref>=1 && ...
        ref<=numel(S.scan_times) && ...
        ~isnat(S.scan_times(ref)), ...
        'Invalid reference scan for R%d.',rid);

    % ------------------------------------------------------------
    % ICE TYPE
    % ------------------------------------------------------------

    types = unique(ICE(rows));

    assert(numel(types)==1, ...
        'Inconsistent ice type for R%d.',rid);

    ridgeIceType(ri) = types(1);

    % ------------------------------------------------------------
    % INITIAL SAIL HEIGHT
    %
    % Earliest QC-valid A10 observation.
    % ------------------------------------------------------------

    firstRow = rows(1);

    kInitial = double(T.ScanIndex(firstRow));

    crest = double(S.mean_crest_height(:));

    modal = double(S.modal_freeboard(:));

    assert(kInitial>=1 && ...
        kInitial<=numel(crest) && ...
        kInitial<=numel(modal), ...
        'Initial scan outside A06 arrays for R%d.',rid);

    initialHeight(ri) = ...
        crest(kInitial)-modal(kInitial);

    assert(isfinite(initialHeight(ri)), ...
        'Initial sail height unavailable for R%d.',rid);

    % ------------------------------------------------------------
    % SNOW ACCUMULATION FOR EVERY WINDOW AND OBSERVATION
    % ------------------------------------------------------------

    for jj = rows(:)'

        k = double(T.ScanIndex(jj));

        assert(isfinite(k) && ...
            k==floor(k) && ...
            k>=1 && ...
            k<=size(S.hydro_profile,1) && ...
            k<=numel(S.scan_times) && ...
            ~isnat(S.scan_times(k)), ...
            'Invalid scan index for R%d.',rid);

        AGE(jj) = days( ...
            S.scan_times(k)-S.scan_times(ref));

        hp = double(S.hydro_profile(k,:));

        xp = linspace( ...
            S.profile_limits(1), ...
            S.profile_limits(2), ...
            numel(hp));

        z = interpolateProfile( ...
            xp,hp,x,maxInterpolationGap);

        assert(all(isfinite(z)), ...
            'Incomplete profile for R%d scan %d.',rid,k);

        assert(all(z>=-1e-9), ...
            'Negative hydro_profile for R%d scan %d.',rid,k);

        % Upstream A06 profiles already clip negative changes.
        z = max(z,0);

        for wi = 1:nW

            width = fixedWidths(wi);

            leftEdge = -width/2;
            rightEdge = width/2;

            % Exact fractional-bin integration.
            binWeights = max(0, ...
                min(x+dx/2,rightEdge) - ...
                max(x-dx/2,leftEdge));

            volume = sum(binWeights.*z);

            VOL(jj,wi) = volume;

            MEAN(jj,wi) = ...
                100*volume/sum(binWeights);

        end

    end

end

% ========================================================================
% 6. CLASSIFY RIDGES USING INITIAL SAIL HEIGHT
% ========================================================================

isLowFYI = ...
    ridgeIceType=="FYI" & ...
    initialHeight<heightThreshold;

isHighFYI = ...
    ridgeIceType=="FYI" & ...
    initialHeight>=heightThreshold;

isSYI = ridgeIceType=="SYI";

nLow = nnz(isLowFYI);
nHigh = nnz(isHighFYI);
nSYI = nnz(isSYI);

fprintf('\n====================================================\n');
fprintf('INITIAL SAIL HEIGHT CLASSIFICATION\n');
fprintf('====================================================\n');

fprintf('FYI H < 1 m:   %d ridges\n',nLow);
fprintf('FYI H >= 1 m:  %d ridges\n',nHigh);
fprintf('SYI:           %d ridges\n',nSYI);
fprintf('Total:         %d ridges\n',nLow+nHigh+nSYI);

assert(nLow+nHigh+nSYI==nRidges, ...
    'Some ridges were not classified.');

% Original manuscript grouping
assert(nLow==5 && nHigh==29 && nSYI==9, ...
    ['Initial-height group counts differ from the ' ...
     'original Figure S2 (5/29/9).']);

% ========================================================================
% 7. REPRODUCE A10 SNOW ACCUMULATION AT 30 M
% ========================================================================

idx30 = find(fixedWidths==selectedWidth,1);

idx60 = find(fixedWidths==referenceWidth,1);

assert(~isempty(idx30) && ~isempty(idx60), ...
    '30 m or 60 m window missing.');

assert(all(isfinite(MEAN(:))) && ...
    all(isfinite(VOL(:))), ...
    'Some reconstructed accumulations are missing.');

error30 = MEAN(:,idx30)-SNOW30;

rmse30 = sqrt(mean(error30.^2));

bias30 = mean(error30);

maxError30 = max(abs(error30));

fprintf('\n====================================================\n');
fprintf('A10 REPRODUCTION AT 30 m\n');
fprintf('====================================================\n');

fprintf('RMSE:          %.6f cm\n',rmse30);
fprintf('Bias:          %.6f cm\n',bias30);
fprintf('Maximum error: %.6f cm\n',maxError30);

% Verify the 30 m response against A10.
assert(rmse30<0.05, ...
    'The 30 m results do not reproduce A10.');

% ========================================================================
% 8. RIDGE-BALANCED LEAVE-ONE-RIDGE-OUT MODEL
%
% For each window:
%   - Leave one ridge out.
%   - Fit season + current W/H to remaining ridges.
%   - Predict all observations of the held-out ridge.
%
% Evaluation weights give equal total weight to
% each of the 43 ridges.
% ========================================================================

X = [ones(N,1),SEASON,WH];

ridgeWeights = zeros(N,1);

for ri = 1:nRidges

    q = RID==ridgeIDs(ri);

    ridgeWeights(q) = 1/nnz(q);

end

ridgeWeights = ...
    ridgeWeights/sum(ridgeWeights);

CVR2 = nan(1,nW);

CVRMSE = nan(1,nW);

for wi = 1:nW

    y = MEAN(:,wi);

    prediction = nan(N,1);

    for ri = 1:nRidges

        test = RID==ridgeIDs(ri);

        train = ~test;

        beta = X(train,:)\y(train);

        prediction(test) = X(test,:)*beta;

    end

    weightedMean = ...
        sum(ridgeWeights.*y);

    totalVariance = sum( ...
        ridgeWeights.*(y-weightedMean).^2);

    predictionMSE = sum( ...
        ridgeWeights.*(prediction-y).^2);

    CVR2(wi) = ...
        1-predictionMSE/totalVariance;

    CVRMSE(wi) = sqrt(predictionMSE);

end

fprintf('\n====================================================\n');
fprintf('MODEL PERFORMANCE: SEASON + CURRENT W/H\n');
fprintf('====================================================\n');

fprintf('%8s %10s %12s\n', ...
    'Width','CV R2','RMSE cm');

for wi = 1:nW

    fprintf('%8.0f %10.3f %12.2f\n', ...
        fixedWidths(wi),CVR2(wi),CVRMSE(wi));

end

% A11 previously reproduced ridge-balanced model CV R2
% approximately 0.617 for the 30 m window.

% ========================================================================
% 9. SELECT FINAL POSITIVE-AGE OBSERVATION PER RIDGE
% ========================================================================

LAST = false(N,1);

for ri = 1:nRidges

    q = find( ...
        RID==ridgeIDs(ri) & AGE>0);

    assert(~isempty(q), ...
        'No positive-age observation for R%d.', ...
        ridgeIDs(ri));

    [~,j] = max(DATE(q));

    LAST(q(j)) = true;

end

assert(nnz(LAST)==nRidges, ...
    'Expected one final observation per ridge.');

LOW = ...
    LAST & ismember(RID,ridgeIDs(isLowFYI));

HIGH = ...
    LAST & ismember(RID,ridgeIDs(isHighFYI));

SYI = ...
    LAST & ismember(RID,ridgeIDs(isSYI));

groups = {LOW,HIGH,SYI};

nGroups = numel(groups);

assert(nnz(LOW)+nnz(HIGH)+nnz(SYI)==nRidges, ...
    'Final observations do not cover all ridges.');

% ========================================================================
% 10. SPATIAL ACCUMULATION STATISTICS
%
% For each group:
%   Median of individual ridge-window mean accumulation.
%   Median integrated snow volume per ridge length.
%   Median fraction of each ridge's 60 m total.
% ========================================================================

medianDepth = nan(nGroups,nW);

medianVolume = nan(nGroups,nW);

medianFraction = nan(nGroups,nW);

for g = 1:nGroups

    q = groups{g};

    assert(nnz(q)>0, ...
        'Empty ridge class.');

    for wi = 1:nW

        medianDepth(g,wi) = ...
            median(MEAN(q,wi));

        medianVolume(g,wi) = ...
            median(VOL(q,wi));

        frac = ...
            VOL(q,wi)./VOL(q,idx60);

        assert(all(isfinite(frac)), ...
            'Invalid reference-volume fraction.');

        medianFraction(g,wi) = ...
            median(frac);

    end

end

fprintf('\n====================================================\n');
fprintf('30 m ACCUMULATION BY INITIAL HEIGHT CLASS\n');
fprintf('====================================================\n');

groupNames = { ...
    'FYI H < 1 m', ...
    'FYI H \geq 1 m', ...
    'SYI'};

for g = 1:nGroups

    fprintf('%-14s: %.2f cm, %.3f m2, %.1f%% of 60 m\n', ...
        groupNames{g}, ...
        medianDepth(g,idx30), ...
        medianVolume(g,idx30), ...
        100*medianFraction(g,idx30));

end

% ========================================================================
% 11. OVERALL 30 M / 60 M FRACTION
% ========================================================================

v30 = VOL(LAST,idx30);

v60 = VOL(LAST,idx60);

valid = ...
    isfinite(v30) & isfinite(v60) & v60>0;

fraction = v30(valid)./v60(valid);

medianFractionAll = ...
    100*median(fraction);

meanFractionAll = ...
    100*mean(fraction);

pooledFraction = ...
    100*sum(v30(valid))/sum(v60(valid));

fprintf('\n====================================================\n');
fprintf('OVERALL 30 m / 60 m ACCUMULATION FRACTION\n');
fprintf('====================================================\n');

fprintf('Ridges: %d\n',nnz(valid));

fprintf('Median ridge fraction: %.1f%%\n', ...
    medianFractionAll);

fprintf('Mean ridge fraction:   %.1f%%\n', ...
    meanFractionAll);

fprintf('Pooled volume fraction: %.1f%%\n', ...
    pooledFraction);

% ========================================================================
% 12. CREATE FIGURE S2
% ========================================================================

fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'Name','Figure S2 - Window sensitivity', ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');

tl = tiledlayout( ...
    fig,2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% ========================================================================
% PANEL (a): PREDICTIVE PERFORMANCE
% ========================================================================

ax1 = nexttile(tl,1);
hold(ax1,'on');

plot(ax1,fixedWidths,CVR2,'-o', ...
    'Color',colorAll, ...
    'MarkerFaceColor',colorAll, ...
    'LineWidth',plotLineWidth, ...
    'MarkerSize',markerSize);

xline(ax1,selectedWidth,'--', ...
    'Color',colorSelected, ...
    'LineWidth',1, ...
    'HandleVisibility','off');

xlabel(ax1,'Window width (m)');
ylabel(ax1,'LORO CV R^2');

title(ax1,'Predictive performance', ...
    'FontWeight','normal', ...
    'FontSize',titleFontSize);

xlim(ax1,[5 61]);
ylim(ax1,[0.30 0.70]);

xticks(ax1,[10 20 30 40 50 60]);

text(ax1,32,CVR2(idx30), ...
    sprintf('30 m: R^2 = %.3f',CVR2(idx30)), ...
    'FontSize',sty.annotation, ...
    'Color',colorAll, ...
    'VerticalAlignment','bottom');

% ========================================================================
% PANEL (b): MEAN ACCUMULATION
% ========================================================================

ax2 = nexttile(tl,2);
hold(ax2,'on');

for g = 1:nGroups

    plot(ax2,fixedWidths,medianDepth(g,:),'-', ...
        'Marker',groupMarkers{g}, ...
        'Color',groupColors(g,:), ...
        'MarkerFaceColor',groupColors(g,:), ...
        'LineWidth',plotLineWidth, ...
        'MarkerSize',markerSize);

end

xline(ax2,selectedWidth,'--', ...
    'Color',colorSelected, ...
    'LineWidth',1, ...
    'HandleVisibility','off');

xlabel(ax2,'Window width (m)');
ylabel(ax2,'Mean accumulation (cm)');

title(ax2,'Mean accumulation within window', ...
    'FontWeight','normal', ...
    'FontSize',titleFontSize);

xlim(ax2,[5 61]);
ylim(ax2,[0 50]);

xticks(ax2,[10 20 30 40 50 60]);

legend(ax2, ...
    {sprintf('FYI, initial H < 1 m (n=%d)',nnz(LOW)), ...
     sprintf('FYI, initial H \\geq 1 m (n=%d)',nnz(HIGH)), ...
     sprintf('SYI (n=%d)',nnz(SYI))}, ...
    'Location','northeast', ...
    'FontSize',legendFontSize, ...
    'Interpreter','tex', ...
    'Box','off');

% ========================================================================
% PANEL (c): INTEGRATED ACCUMULATION
% ========================================================================

ax3 = nexttile(tl,3);
hold(ax3,'on');

for g = 1:nGroups

    plot(ax3,fixedWidths,medianVolume(g,:),'-', ...
        'Marker',groupMarkers{g}, ...
        'Color',groupColors(g,:), ...
        'MarkerFaceColor',groupColors(g,:), ...
        'LineWidth',plotLineWidth, ...
        'MarkerSize',markerSize);

end

xline(ax3,selectedWidth,'--', ...
    'Color',colorSelected, ...
    'LineWidth',1, ...
    'HandleVisibility','off');

xlabel(ax3,'Window width (m)');
ylabel(ax3,'Accumulation per ridge length (m^2)');

title(ax3,'Cumulative snow volume', ...
    'FontWeight','normal', ...
    'FontSize',titleFontSize);

xlim(ax3,[5 61]);

xticks(ax3,[10 20 30 40 50 60]);

% ========================================================================
% PANEL (d): FRACTION OF 60 m VOLUME
% ========================================================================

ax4 = nexttile(tl,4);
hold(ax4,'on');

for g = 1:nGroups

    plot(ax4,fixedWidths, ...
        100*medianFraction(g,:),'-', ...
        'Marker',groupMarkers{g}, ...
        'Color',groupColors(g,:), ...
        'MarkerFaceColor',groupColors(g,:), ...
        'LineWidth',plotLineWidth, ...
        'MarkerSize',markerSize);

end

xline(ax4,selectedWidth,'--', ...
    'Color',colorSelected, ...
    'LineWidth',1, ...
    'HandleVisibility','off');

yline(ax4,80,':', ...
    'Color',[0.55 0.55 0.55], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

yline(ax4,90,':', ...
    'Color',[0.55 0.55 0.55], ...
    'LineWidth',0.8, ...
    'HandleVisibility','off');

xlabel(ax4,'Window width (m)');
ylabel(ax4,'Fraction of 60 m volume (%)');

title(ax4,'Snow-volume fraction', ...
    'FontWeight','normal', ...
    'FontSize',titleFontSize);

xlim(ax4,[5 61]);
ylim(ax4,[0 105]);

xticks(ax4,[10 20 30 40 50 60]);
yticks(ax4,[0 20 40 60 80 100]);

% ========================================================================
% 13. COMMON FORMATTING
% ========================================================================

axesList = [ax1 ax2 ax3 ax4];

panelLetters = {'(a)','(b)','(c)','(d)'};

for i = 1:numel(axesList)

    ax = axesList(i);

    ax.FontName = fontName;
    ax.FontSize = tickFontSize;
    ax.LineWidth = 0.8;

    ax.TickDir = 'in';
    ax.TickLength = [0.012 0.012];

    ax.Box = 'on';

    ax.XLabel.FontSize = axisLabelSize;
    ax.YLabel.FontSize = axisLabelSize;

    grid(ax,'off');

    text(ax,-0.12,1.04,panelLetters{i}, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'FontName',fontName, ...
        'FontSize',panelLetterSize, ...
        'FontWeight','normal', ...
        'Color',[0 0 0], ...
        'Clipping','off');

end

drawnow;

% ========================================================================
% 14. EXPORT
% ========================================================================

exportgraphics(fig,outputFile, ...
    'Resolution',sty.dpi, ...
    'BackgroundColor','white');
fprintf('\n====================================================\n');
fprintf('A20 - FIGURE S2 COMPLETED\n');
fprintf('====================================================\n');

fprintf('30 m CV R2: %.6f\n',CVR2(idx30));
fprintf('30 m CV RMSE: %.4f cm\n',CVRMSE(idx30));

fprintf('30 m reconstruction RMSE: %.6f cm\n',rmse30);

fprintf('Initial-height groups: %d / %d / %d\n', ...
    nLow,nHigh,nSYI);

fprintf('\nSaved figure:\n%s\n',outputFile);

% ========================================================================
% LOCAL FUNCTION - PROFILE INTERPOLATION
% ========================================================================

function zq = interpolateProfile(x0,z0,xq,maxGap)

    x0 = x0(:);
    z0 = z0(:);
    xq = xq(:)';

    good = isfinite(x0) & isfinite(z0);

    x0 = x0(good);
    z0 = z0(good);

    if numel(x0)<2

        zq = nan(size(xq));
        return

    end

    [x0,order] = sort(x0);
    z0 = z0(order);

    [x0,idx] = unique(x0,'stable');
    z0 = z0(idx);

    zq = interp1(x0,z0,xq,'linear',NaN);

    % Do not interpolate across large missing-data gaps.
    gaps = find(diff(x0)>maxGap);

    for k = gaps(:)'

        zq(xq>x0(k) & xq<x0(k+1)) = NaN;

    end

end
