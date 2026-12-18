% ================================================================
% A21 - FIGURE S2: RIDGE MORPHOLOGY AND SNOW ACCUMULATION
%
% (a) Initial morphology -> maximum sail accumulation
% (b) Current morphology -> concurrent sail accumulation
% (c) Current morphology -> concurrent 30 m accumulation
%
% INITIAL PREDICTORS:
%   Sail height
%   Sail width (12-direction minimum; modal freeboard + 0.45 m)
%   Width-to-height ratio (W/H)
%   Small-scale roughness (P95-P05)
%   Height + roughness
%
% CURRENT PREDICTORS:
%   Sail height
%   Corrected sail width (modal + 0.45 m)
%   Width-to-height ratio (W/H)
%   Small-scale roughness (P95-P05)
%   W/H + seasonal date
%
% SNOW RESPONSES:
%   Maximum sail: A07 maximum_snow_accumulation
%   Current sail: reconstructed A06 profiles at current scan edges
%   Current 30 m: A10 Snow30_cm
%
% All available FYI and SYI tracked ridges.
%
% Validation:
%   Unweighted OLS model fitting
%   Ridge-balanced leave-one-ridge-out CV
%   Same observations for panels (b) and (c)
%
% Saves Figure S2 as a 300 dpi PNG by default.
% ================================================================
clear; close all

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.24685;
sty.height       = 10.768;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Arial';
sty.tick         = 11;
sty.label        = 10;
sty.title        = 10;
sty.panel        = 10;
sty.barValue     = 10;

% ================================================================
% SETTINGS
% ================================================================
base = ...
    fileparts(fileparts(mfilename('fullpath')));
inputFile = fullfile(base,'processed', ...
    'ridge_width_corrected.mat');
dataDir = fullfile(base,'processed','ridge_statistics');
figureDir = fullfile(base,'figures');
if ~isfolder(figureDir)
    mkdir(figureDir);
end
outputFile = fullfile(figureDir,'FigS2_predictors.png');
saveFigure = true;
fontName = sty.fontName;
fontSize = sty.tick;
titleSize = sty.title;
valueSize = sty.barValue;
% Consistent colors
colorOther = [0.70 0.72 0.75];
colorMain  = [0.20 0.48 0.73];
colorWH    = [0.42 0.47 0.54];
assert(isfile(inputFile),'Missing A40 input.');
assert(isfolder(dataDir),'Missing ridge statistics directory.');
% ================================================================
% LOAD A40 OBSERVATIONS
% ================================================================
S = load(inputFile,'CorrectedObservations');
T = S.CorrectedObservations;
clear S
required = { ...
    'RidgeID','ScanIndex','Snow30_cm', ...
    'H_A35_m','W_min_m','WH_min','QCpass'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Missing required A10 variables.');

% Accept both numeric ridge IDs and text IDs such as "R23".
if isnumeric(T.RidgeID)
    T.RidgeNumber = double(T.RidgeID(:));
else
    ridgeLabels = regexprep(strtrim(string(T.RidgeID(:))), ...
        '^[Rr]','');
    T.RidgeNumber = str2double(ridgeLabels);
end
assert(all(isfinite(T.RidgeNumber) & ...
    T.RidgeNumber == fix(T.RidgeNumber)), ...
    'Invalid ridge identifiers in A10.');

% Reuse SeasonDay if present; otherwise derive it from A10 dates.
% SeasonDay counts days since 1 October 2019.
if ~ismember('SeasonDay',T.Properties.VariableNames)
    if ismember('DateNum',T.Properties.VariableNames)
        datesIn = T.DateNum;
    elseif ismember('Date',T.Properties.VariableNames)
        datesIn = T.Date;
    else
        error('A10 has neither SeasonDay nor DateNum/Date.');
    end
    if isdatetime(datesIn)
        dateTime = datesIn;
    else
        dateTime = datetime(double(datesIn), ...
            'ConvertFrom','datenum');
    end
    T.SeasonDay = days( ...
        dateshift(dateTime,'start','day') - datetime(2019,10,1));
end

T = T(logical(T.QCpass),:);
T = sortrows(T,{'RidgeNumber','ScanIndex'});
nA40 = height(T);
ridgeID = double(T.RidgeNumber(:));
scanIndex = double(T.ScanIndex(:));
% ================================================================
% LOAD SAVED RIDGE STATISTICS
% ================================================================
currentR = nan(nA40,1);
currentSailSnow = nan(nA40,1);
ids = unique(ridgeID);
% INITIAL DATA:
% 1 RidgeID
% 2 Initial sail height
% 3 Initial corrected 12-direction minimum sail width
% 4 Initial W/H
% 5 Initial P95-P05 roughness
% 6 Maximum observed sail accumulation (cm)
initialData = nan(numel(ids),6);
for j = 1:numel(ids)
    rid = ids(j);
    rows = find(ridgeID==rid);
    statsFile = fullfile(dataDir, ...
        sprintf('R%d_statistics.mat',rid));
    assert(isfile(statsFile), ...
        'Missing reproduced ridge statistics for R%d: %s',rid,statsFile);
    A = load(statsFile);
    assert(isfield(A,'ridge_predictors'), ...
        ['R%d: missing A07 initial ridge_predictors in reproduced ' ...
         'statistics file. Check A07 processing.'],rid);
    assert(isfield(A,'ref_idx') && isscalar(A.ref_idx), ...
        'R%d: missing A06 reference-scan index.',rid);
    % Reconstruct current roughness from A06 profiles
    % if current predictors are not saved.

    if ~isfield(A,'current_ridge_predictors') && ...
       ~isfield(A,'current_ridge_predictors_zero')

        neededScans = unique(scanIndex(rows));

        rrFallback = a21_currentRoughness( ...
            A,neededScans,rid);

        A.current_ridge_predictors = struct( ...
            'current_smallscale_p95p05',rrFallback);

    end
    % ============================================================
    % INITIAL MORPHOLOGY
    % ============================================================
    if isfield(A,'ridge_predictors')
        P = A.ridge_predictors;
        requiredP = { ...
            'initial_sail_height', ...
            'initial_smallscale_p95p05', ...
            'maximum_snow_accumulation'};
        assert(all(isfield(P,requiredP)), ...
            'R%d: missing initial A07 predictor fields.',rid);

        % Use the same corrected-width definition as panels (b,c).
        % Match to the EXACT A06 reference scan; never substitute the
        % first available later QC scan (as verified by the diagnostic).
        refScan = double(A.ref_idx);
        refRows = rows(scanIndex(rows)==refScan);
        assert(isscalar(refRows), ...
            ['R%d: expected exactly one QC-passing corrected width ' ...
             'at A06 reference scan %g; found %d.'], ...
            rid,refScan,numel(refRows));

        h0 = double(P.initial_sail_height);
        w0 = double(T.W_min_m(refRows));
        r0 = double(P.initial_smallscale_p95p05);
        smax = double(P.maximum_snow_accumulation);
        assert(isscalar(h0) && isscalar(w0) && ...
            isscalar(r0) && isscalar(smax) && ...
            all(isfinite([h0 w0 r0 smax])) && ...
            h0>0 && w0>0, ...
            'R%d: invalid initial reference predictors.',rid);
        initialData(j,:) = [ ...
            rid, h0, w0, w0/h0, r0, 100*smax];
    end
    % ============================================================
    % CURRENT SMALL-SCALE ROUGHNESS
    % ============================================================
    rr = [];
    if isfield(A,'current_ridge_predictors') && ...
       isfield(A.current_ridge_predictors, ...
       'current_smallscale_p95p05')
        rr = A.current_ridge_predictors. ...
            current_smallscale_p95p05;
    elseif isfield(A,'current_ridge_predictors_zero') && ...
           isfield(A.current_ridge_predictors_zero, ...
           'current_smallscale_p95p05')
        rr = A.current_ridge_predictors_zero. ...
            current_smallscale_p95p05;
    end
    if ~isnumeric(rr)
        rr = [];
    end
    rr = double(rr(:));
    % ============================================================
    % CURRENT SAIL SNOW ACCUMULATION
    % Identical to A86: positive hydrostatic change per section,
    % averaged inside the sail edges of the CURRENT scan.
    % Neither final-sail edges nor future morphology are used.
    % ============================================================

    requiredS = {'centered_profiles','ref_idx','profile_limits', ...
                 'sail_left_centered','sail_right_centered', ...
                 'hydro_factor'};
    assert(all(isfield(A,requiredS)), ...
        'Missing A5 profile fields for R%d.',rid);

    reference = A.centered_profiles{A.ref_idx};
    assert(~isempty(reference),'Empty reference profiles for R%d.',rid);

    distance = linspace(A.profile_limits(1), ...
        A.profile_limits(2),size(reference,2));

    % ============================================================
    % MATCH USING A40 SCAN INDEX
    % ============================================================

    k = scanIndex(rows);
    validR = isfinite(k) & k==floor(k) & ...
             k>=1 & k<=numel(rr);
    currentR(rows(validR)) = rr(k(validR));

    for ii = rows(:)'

        scanK = scanIndex(ii);
        if ~isfinite(scanK) || scanK~=floor(scanK) || ...
           scanK<1 || scanK>numel(A.centered_profiles)
            continue
        end

        now = A.centered_profiles{scanK};
        if isempty(now)
            continue
        end

        assert(isequal(size(now),size(reference)), ...
            'R%d scan %d: section dimensions differ.',rid,scanK);

        sectionMean = nan(size(now,1),1);

        for isec = 1:size(now,1)
            left = A.sail_left_centered(isec,scanK);
            right = A.sail_right_centered(isec,scanK);

            if ~isfinite(left) || ~isfinite(right) || left>=right
                continue
            end

            df = now(isec,:) - reference(isec,:);
            hydro = max(df,0)*A.hydro_factor(scanK);
            inside = distance>=left & distance<=right;
            values = hydro(inside);
            values = values(isfinite(values));

            if ~isempty(values)
                sectionMean(isec) = mean(values);
            end
        end

        if any(isfinite(sectionMean))
            currentSailSnow(ii) = ...
                100*mean(sectionMean,'omitnan');
        end
    end

end
% ================================================================
% COMMON OBSERVATION SAMPLE
% ================================================================
valid = ...
    isfinite(double(T.RidgeNumber(:))) & ...
    isfinite(double(T.ScanIndex(:))) & ...
    isfinite(double(T.SeasonDay(:))) & ...
    isfinite(double(T.Snow30_cm(:))) & ...
    isfinite(double(T.H_A35_m(:))) & ...
    double(T.H_A35_m(:))>0 & ...
    isfinite(double(T.W_min_m(:))) & ...
    double(T.W_min_m(:))>0 & ...
    isfinite(double(T.WH_min(:))) & ...
    double(T.WH_min(:))>0 & ...
    isfinite(currentR) & ...
    isfinite(currentSailSnow);
% Keep ridges with complete initial morphology.
validInitial = isfinite(initialData(:,1));
valid = valid & ismember( ...
    ridgeID,initialData(validInitial,1));
T = T(valid,:);
currentR = currentR(valid);
currentSailSnow = currentSailSnow(valid);
ridge = double(T.RidgeNumber(:));
season = double(T.SeasonDay(:))/100;
H = double(T.H_A35_m(:));
W = double(T.W_min_m(:));
WH = double(T.WH_min(:));
R = currentR(:);
snowSail = currentSailSnow(:);
snow30 = double(T.Snow30_cm(:));
% Require at least two observations per physical ridge.
uniqueRidges = unique(ridge);
keep = false(numel(ridge),1);
for j = 1:numel(uniqueRidges)
    q = ridge==uniqueRidges(j);
    keep(q) = nnz(q)>=2;
end
ridge = ridge(keep);
season = season(keep);
H = H(keep);
W = W(keep);
WH = WH(keep);
R = R(keep);
snowSail = snowSail(keep);
snow30 = snow30(keep);
uniqueRidges = unique(ridge);
nR = numel(uniqueRidges);
nObs = numel(ridge);
assert(nR>=10,'Too few complete tracked ridges.');
% ================================================================
% MATCH INITIAL DATA TO THE SAME RIDGES
% ================================================================
[matched,loc] = ismember( ...
    uniqueRidges,initialData(:,1));
assert(all(matched), ...
    'Missing initial predictor records.');
I = initialData(loc,:);
assert(all(isfinite(I(:))), ...
    'Nonfinite initial predictor values.');
H0 = I(:,2);
W0 = I(:,3);
WH0 = I(:,4);
R0 = I(:,5);
snowMaxSail = I(:,6);
% ================================================================
% SAMPLE SUMMARY
% ================================================================
fprintf('\n');
fprintf('====================================================\n');
fprintf('A21 - FIGURE S3: THREE-PANEL COMPARISON\n');
fprintf('====================================================\n');
fprintf('A40 QC observations: %d\n',nA40);
fprintf('Matched current observations: %d\n',nObs);
fprintf('Physical ridges: %d\n',nR);
fprintf('Sail response: current-survey sail edges (A86 definition)\n');
fprintf('\nPanel samples:\n');
fprintf('(a) Initial -> maximum sail: %d ridges\n',nR);
fprintf('(b) Current -> sail: %d observations\n',nObs);
fprintf('(c) Current -> 30 m: %d observations\n',nObs);
assert(nObs==385 && nR==43, ...
    'Unexpected sample size; check input data.');
% ================================================================
% MODEL DEFINITIONS
% ================================================================
initialNames = {
    'Sail height'
    'Sail width'
    'W/H'
    'Small-scale roughness'
    'Height + roughness'
};
currentNames = {
    'Sail height'
    'Sail width'
    'W/H'
    'Small-scale roughness'
    'W/H + seasonal date'
};
% INITIAL -> MAXIMUM SAIL ACCUMULATION
Xinitial = {
    H0
    W0
    WH0
    R0
    [H0 R0]
};
% CURRENT -> CURRENT ACCUMULATION
Xcurrent = {
    H
    W
    WH
    R
    [WH season]
};
% ================================================================
% CROSS-VALIDATION
% ================================================================
nInitial = numel(Xinitial);
nCurrent = numel(Xcurrent);
R2initial = nan(nInitial,1);
RMSEinitial = nan(nInitial,1);
R2sail = nan(nCurrent,1);
RMSEsail = nan(nCurrent,1);
R2snow30 = nan(nCurrent,1);
RMSEsnow30 = nan(nCurrent,1);
% Initial morphology: one maximum per ridge.
for m = 1:nInitial
    [R2initial(m),RMSEinitial(m)] = ...
        ridgeBalancedLORO( ...
        Xinitial{m},snowMaxSail,uniqueRidges);
end
% Current morphology: all matched ridge-date observations.
for m = 1:nCurrent
    [R2sail(m),RMSEsail(m)] = ...
        ridgeBalancedLORO( ...
        Xcurrent{m},snowSail,ridge);
    [R2snow30(m),RMSEsnow30(m)] = ...
        ridgeBalancedLORO( ...
        Xcurrent{m},snow30,ridge);
end
% ================================================================
% PRINT MODEL RESULTS
% ================================================================
panelNames = {
    '(a) INITIAL -> MAXIMUM SAIL ACCUMULATION'
    '(b) CURRENT -> CURRENT SAIL ACCUMULATION'
    '(c) CURRENT -> CURRENT 30 M ACCUMULATION'
};
scoreSets = {R2initial,R2sail,R2snow30};
rmseSets = {RMSEinitial,RMSEsail,RMSEsnow30};
nameSets = {initialNames,currentNames,currentNames};
for p = 1:3
    fprintf('\n');
    fprintf('====================================================\n');
    fprintf('%s\n',panelNames{p});
    fprintf('====================================================\n');
    names = nameSets{p};
    r2 = scoreSets{p};
    rmse = rmseSets{p};
    fprintf('%-30s %10s %10s\n', ...
        'Predictor','CV R2','RMSE cm');
    for m = 1:numel(r2)
        fprintf('%-30s %10.3f %10.2f\n', ...
            names{m},r2(m),rmse(m));
    end
end
% ================================================================
% FIGURE S3
% ================================================================
fig = figure( ...
    'Color','w', ...
    'Units','inches', ...
    'Position',[1 1 sty.canvasWidth sty.height], ...
    'Name','Figure S3 - Ridge morphology predictors', ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
% Consistent manually positioned panels.
left = 0.30;
plotWidth = 0.65;
panelHeight = 0.245;
ax1 = axes(fig, ...
    'Position',[left 0.715 plotWidth panelHeight]);
ax2 = axes(fig, ...
    'Position',[left 0.395 plotWidth panelHeight]);
ax3 = axes(fig, ...
    'Position',[left 0.075 plotWidth panelHeight]);
allScores = [R2initial;R2sail;R2snow30];
% Identical limits for visual comparison.
xMin = min(-0.20, ...
    floor(min(allScores)*10)/10-0.05);
xMax = max(0.75, ...
    ceil(max(allScores)*10)/10+0.08);
% ================================================================
% PANEL (a)
% ================================================================
plotPredictorPanel( ...
    ax1,R2initial,initialNames, ...
    xMin,xMax,4, ...
    colorOther,colorMain,colorWH,valueSize);
title(ax1, ...
    'Initial morphology - maximum sail accumulation', ...
    'FontSize',titleSize, ...
    'FontWeight','normal');
% ================================================================
% PANEL (b)
% ================================================================
plotPredictorPanel( ...
    ax2,R2sail,currentNames, ...
    xMin,xMax,5, ...
    colorOther,colorMain,colorWH,valueSize);
title(ax2, ...
    'Current morphology - current-sail accumulation', ...
    'FontSize',titleSize, ...
    'FontWeight','normal');
% ================================================================
% PANEL (c)
% ================================================================
plotPredictorPanel( ...
    ax3,R2snow30,currentNames, ...
    xMin,xMax,5, ...
    colorOther,colorMain,colorWH,valueSize);
title(ax3, ...
    'Current morphology - 30 m accumulation', ...
    'FontSize',titleSize, ...
    'FontWeight','normal');
% ================================================================
% COMMON FIGURE FORMATTING
% ================================================================
axesList = [ax1 ax2 ax3];
for j = 1:3
    ax = axesList(j);
    ax.FontName = fontName;
    ax.FontSize = fontSize;
    ax.LineWidth = 0.8;
    ax.Box = 'on';
    ax.TickDir = 'in';
    ax.TickLength = [0.012 0.012];
    grid(ax,'off');
    xlabel(ax,'Ridge-balanced LORO CV R^2', ...
        'FontSize',sty.label);
    % Panel letters outside the upper-left corner.
    text(ax,-0.035,1.08, ...
        sprintf('(%c)','a'+j-1), ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'FontSize',sty.panel, ...
        'FontWeight','normal', ...
        'Clipping','off');
end
drawnow;
% ================================================================
% SAVE FIGURE BY DEFAULT
% ================================================================
if saveFigure
    exportgraphics(fig,outputFile, ...
        'Resolution',sty.dpi, ...
        'BackgroundColor','white');
    fprintf('\nSaved Figure S2:\n%s\n',outputFile);
end
% ================================================================
% LOCAL FUNCTION: HORIZONTAL PREDICTOR BARS
% ================================================================
function plotPredictorPanel( ...
    ax,values,labels,xMin,xMax,highlightIndex, ...
    colorOther,colorMain,colorWH,valueSize)
    hold(ax,'on');
    n = numel(values);
    b = barh(ax,1:n,values,0.60);
    colors = repmat(colorOther,n,1);
    % W/H-only predictor: dark grey.
    colors(3,:) = colorWH;
    % Strongest selected predictor: blue.
    colors(highlightIndex,:) = colorMain;
    b.FaceColor = 'flat';
    b.CData = colors;
    b.EdgeColor = 'none';
    ax.YDir = 'reverse';
    ax.YTick = 1:n;
    ax.YTickLabel = labels;
    ax.TickLabelInterpreter = 'none';
    xlim(ax,[xMin xMax]);
    ylim(ax,[0.4 n+0.6]);
    % Zero reference line.
    xline(ax,0,':', ...
        'Color',[0.45 0.45 0.45], ...
        'LineWidth',0.9, ...
        'HandleVisibility','off');
    % Numerical R2 values.
    for k = 1:n
        if values(k)>=0
            tx = values(k)+0.012;
            ha = 'left';
        else
            tx = values(k)-0.012;
            ha = 'right';
        end
        text(ax,tx,k,sprintf('%.3f',values(k)), ...
            'HorizontalAlignment',ha, ...
            'VerticalAlignment','middle', ...
            'FontSize',valueSize, ...
            'Color',[0.12 0.12 0.12], ...
            'Clipping','off');
    end
end
% ================================================================
% LOCAL FUNCTION: RIDGE-BALANCED LORO VALIDATION
% ================================================================
function [cvR2,rmse] = ridgeBalancedLORO(X,y,ridge)
    X = double(X);
    y = double(y(:));
    ridge = double(ridge(:));
    n = numel(y);
    assert(size(X,1)==n && numel(ridge)==n, ...
        'Predictor, response and ridge dimensions differ.');
    assert(all(isfinite(X(:))) && all(isfinite(y)), ...
        'Nonfinite model inputs.');
    ids = unique(ridge);
    nR = numel(ids);
    assert(nR>=5,'Too few ridges for LORO.');
    D = [ones(n,1),X];
    prediction = nan(n,1);
    weights = zeros(n,1);
    for j = 1:nR
        test = ridge==ids(j);
        train = ~test;
        % Equal total evaluation weight per physical ridge.
        weights(test) = 1/nnz(test);
        % Unweighted OLS model fitting.
        beta = D(train,:)\y(train);
        prediction(test) = D(test,:)*beta;
    end
    weights = weights/sum(weights);
    ybar = sum(weights.*y);
    SST = sum(weights.*(y-ybar).^2);
    assert(SST>0,'Response has zero variance.');
    err = y-prediction;
    cvR2 = 1-sum(weights.*err.^2)/SST;
    rmse = sqrt(sum(weights.*err.^2));
end
% ================================================================
% RECONSTRUCT CURRENT SMALL-SCALE ROUGHNESS
%
% Roughness definition:
%   Current sail boundaries
%   5 m moving-mean detrending
%   P95-P05 of pooled residuals
%
% Reads existing A06 profiles only.
% No files modified.
% ================================================================

function rr = a21_currentRoughness(S,neededScans,rid)

    required = { ...
        'centered_profiles', ...
        'profile_limits', ...
        'sail_left_centered', ...
        'sail_right_centered', ...
        'scan_times'};

    assert(all(isfield(S,required)), ...
        'R%d: missing A06 profile fields.',rid);

    nScans = numel(S.scan_times);

    rr = nan(nScans,1);

    for k = neededScans(:)'

        assert(k>=1 && k<=nScans && k==fix(k), ...
            'R%d: invalid scan index.',rid);

        profiles = S.centered_profiles{k};

        assert(~isempty(profiles), ...
            'R%d scan %d: profiles missing.',rid,k);

        nSections = size(profiles,1);
        nPoints = size(profiles,2);

        distance = linspace( ...
            double(S.profile_limits(1)), ...
            double(S.profile_limits(2)), ...
            nPoints);

        resolution = abs(distance(2)-distance(1));

        smoothPx = max(3,round(5/resolution));

        residuals = [];

        for j = 1:nSections

            left = S.sail_left_centered(j,k);
            right = S.sail_right_centered(j,k);

            if ~isfinite(left) || ~isfinite(right)
                continue
            end

            inside = distance>=left & distance<=right;

            z = double(profiles(j,inside));

            if sum(isfinite(z))<5
                continue
            end

            zFill = fillmissing( ...
                z,'linear','EndValues','nearest');

            if numel(zFill)<3
                continue
            end

            windowHere = max( ...
                3,min(smoothPx,numel(zFill)));

            zSmooth = smoothdata( ...
                zFill,'movmean',windowHere);

            residual = zFill-zSmooth;

            residual = residual(isfinite(residual));

            if isempty(residual)
                continue
            end

            residuals = [ ...
                residuals; residual(:)]; %#ok<AGROW>

        end

        if ~isempty(residuals)

            rr(k) = ...
                prctile(residuals,95) - ...
                prctile(residuals,5);

        end

    end

    assert(all(isfinite(rr(neededScans))), ...
        'R%d: incomplete reconstructed roughness.',rid);

end