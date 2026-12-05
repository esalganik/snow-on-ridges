% ================================================================
% DIAGNOSTIC - CURRENT SAIL VS FIXED 30 M WINDOW
%
% Tests the influence of early accumulation stages,
% current sail width and accumulation magnitude
% on ridge-balanced LORO predictive performance.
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
%   Maximum sail: A6 maximum_snow_accumulation
%   Current sail: reconstructed A5 profiles at current scan edges
%   Current 30 m: A40 Snow30_cm
%
% All available FYI and SYI tracked ridges.
%
% Validation:
%   Unweighted OLS model fitting
%   Ridge-balanced leave-one-ridge-out CV
%   Same observations for panels (b) and (c)
%
% Diagnostic comparison of current-sail and fixed-window predictive performance.
% Does not regenerate the manuscript figure.
% ================================================================
clear; close all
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
outputFile = fullfile(figureDir,'diagnostic_sail_vs_fixed_window.png');
saveFigure = false;
fontName = 'Arial';
fontSize = 9;
titleSize = 10;
valueSize = 8;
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
% Original A43g uses days since 01 Oct 2019.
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
    % Reconstruct current roughness from reproduced A06 profiles
    % when the original A7 current predictors are not saved.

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
        assert(numel(refRows)==1, ...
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
% DIAGNOSTIC: CURRENT SAIL VS FIXED 30 M WINDOW
% ================================================================

age = double(T.AgeDays(keep));

assert(nObs==385 && nR==43, ...
    'Unexpected sample size.');

assert(all(isfinite(age)) && all(age>=0), ...
    'Invalid reference-relative observation ages.');

X = [WH season];

Y = [snowSail snow30];

modelNames = {'Current sail','Fixed 30 m'};

% ================================================================
% 1. REPRODUCE ORIGINAL CROSS-VALIDATION
% ================================================================

R2 = nan(1,2);
RMSE = nan(1,2);
pred = nan(nObs,2);

fprintf('\n============================================\n');
fprintf('1. ORIGINAL MODEL COMPARISON\n');
fprintf('============================================\n');

fprintf('Observations: %d\n',nObs);
fprintf('Ridges:       %d\n',nR);

for m = 1:2

    [R2(m),RMSE(m),pred(:,m)] = ...
        ridgeBalancedLORO(X,Y(:,m),ridge);

    fprintf('%-15s: R2 = %.4f, RMSE = %.2f cm\n', ...
        modelNames{m},R2(m),RMSE(m));

end

fprintf('R2 advantage of fixed window: %+.4f\n', ...
    R2(2)-R2(1));

E = Y-pred;

% Ridge-balanced full-sample weights

weights = zeros(nObs,1);

for j = 1:nR

    q = ridge==uniqueRidges(j);
    weights(q) = 1/nnz(q);

end

weights = weights/sum(weights);

% Full-sample response variability
% Needed to compare errors between different response variables.

yMean = sum(weights.*Y,1);
yVar = sum(weights.*(Y-yMean).^2,1);

fprintf('\nResponse standard deviations:\n');
fprintf('Current sail: %.2f cm\n',sqrt(yVar(1)));
fprintf('Fixed 30 m:   %.2f cm\n',sqrt(yVar(2)));

% Positive values indicate a larger standardized error
% for the current-sail model.

dLoss = E(:,1).^2/yVar(1) - ...
        E(:,2).^2/yVar(2);

% ================================================================
% 2. EXCLUDE EARLY OBSERVATIONS AND REFIT
% ================================================================

thresholds = [-1 0 15 30 45 60];

nTests = numel(thresholds);

N = nan(nTests,1);
NR = nan(nTests,1);

R2test = nan(nTests,2);
RMSEtest = nan(nTests,2);

fprintf('\n============================================\n');
fprintf('2. EXCLUDING EARLY OBSERVATIONS\n');
fprintf('============================================\n');

fprintf(['%10s %6s %6s %10s %10s %10s ' ...
         '%10s %10s\n'], ...
    'Age > d','N','Ridges', ...
    'R2 sail','R2 30m','Delta R2', ...
    'RMSE sail','RMSE 30m');

for j = 1:nTests

    q = age>thresholds(j);

    N(j) = nnz(q);
    NR(j) = numel(unique(ridge(q)));

    if NR(j)<5
        continue
    end

    for m = 1:2

        [R2test(j,m),RMSEtest(j,m)] = ...
            ridgeBalancedLORO( ...
            X(q,:),Y(q,m),ridge(q));

    end

    fprintf(['%10.0f %6d %6d %10.3f %10.3f ' ...
             '%+10.3f %10.2f %10.2f\n'], ...
        thresholds(j),N(j),NR(j), ...
        R2test(j,1),R2test(j,2), ...
        R2test(j,2)-R2test(j,1), ...
        RMSEtest(j,1),RMSEtest(j,2));

end

% ================================================================
% 3. ORIGINAL MODEL ERRORS BY ACCUMULATION STAGE
%
% No refitting here.
% Evaluates the original LORO predictions by observation age.
% ================================================================

ageMasks = { ...
    age==0
    age>0 & age<=15
    age>15 & age<=30
    age>30 & age<=60
    age>60 & age<=120
    age>120};

ageLabels = { ...
    'Reference'
    '1-15 days'
    '16-30 days'
    '31-60 days'
    '61-120 days'
    '>120 days'};

fprintf('\n============================================\n');
fprintf('3. ORIGINAL ERRORS BY OBSERVATION AGE\n');
fprintf('============================================\n');

printGroupedErrors(ageMasks,ageLabels, ...
    Y,E,ridge,dLoss,weights);

% ================================================================
% 4. ORIGINAL MODEL ERRORS BY CURRENT SAIL WIDTH
% ================================================================

widthMasks = { ...
    W<5
    W>=5 & W<10
    W>=10 & W<15
    W>=15};

widthLabels = { ...
    '<5 m'
    '5-10 m'
    '10-15 m'
    '>=15 m'};

fprintf('\n============================================\n');
fprintf('4. ORIGINAL ERRORS BY CURRENT SAIL WIDTH\n');
fprintf('============================================\n');

printGroupedErrors(widthMasks,widthLabels, ...
    Y,E,ridge,dLoss,weights);

% ================================================================
% 5. ORIGINAL ERRORS BY ACCUMULATION MAGNITUDE
%
% Use the SAME grouping variable for both models.
% ================================================================

snowMasks = { ...
    snow30<=1
    snow30>1 & snow30<=5
    snow30>5 & snow30<=10
    snow30>10 & snow30<=20
    snow30>20};

snowLabels = { ...
    '0-1 cm'
    '1-5 cm'
    '5-10 cm'
    '10-20 cm'
    '>20 cm'};

fprintf('\n============================================\n');
fprintf('5. ORIGINAL ERRORS BY 30 M ACCUMULATION\n');
fprintf('============================================\n');

printGroupedErrors(snowMasks,snowLabels, ...
    Y,E,ridge,dLoss,weights);

% ================================================================
% 6. DIAGNOSTIC FIGURE
% ================================================================

figure('Color','w', ...
    'Position',[100 100 1100 800]);

tl = tiledlayout(2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

cc = [0.83 0.42 0.23;
      0.16 0.46 0.74];

% (a) Cross-validation sensitivity to early observations

ax = nexttile(tl);
hold(ax,'on');

for m = 1:2

    plot(ax,thresholds,R2test(:,m),'-o', ...
        'Color',cc(m,:), ...
        'LineWidth',1.8, ...
        'MarkerFaceColor',cc(m,:), ...
        'DisplayName',modelNames{m});

end

ax.XTick = thresholds;
ax.XTickLabel = {'All','0','15','30','45','60'};

xlabel(ax,'Excluded initial period (days)');
ylabel(ax,'Ridge-balanced LORO R^2');
title(ax,'(a) Excluding early observations');

legend(ax,'Location','best','Box','off');
box(ax,'on');

% (b) Accumulation magnitude versus age

ax = nexttile(tl);
hold(ax,'on');

scatter(ax,age,snowSail,20,cc(1,:), ...
    'filled','MarkerFaceAlpha',0.35);

scatter(ax,age,snow30,20,cc(2,:), ...
    'filled','MarkerFaceAlpha',0.35);

xlabel(ax,'Days since reference survey');
ylabel(ax,'Snow accumulation (cm)');
title(ax,'(b) Accumulation evolution');

box(ax,'on');

% (c) Standardized error difference versus age

ax = nexttile(tl);
hold(ax,'on');

scatter(ax,age,dLoss,22, ...
    [0.35 0.35 0.35],'filled', ...
    'MarkerFaceAlpha',0.45);

yline(ax,0,'k:');

plotGroupedLoss(ax,age,ageMasks, ...
    ridge,dLoss,cc(2,:));

xlabel(ax,'Days since reference survey');
ylabel(ax,'Standardized squared-error difference');
title(ax,'(c) Error difference versus age');

box(ax,'on');

% (d) Standardized error difference versus sail width

ax = nexttile(tl);
hold(ax,'on');

scatter(ax,W,dLoss,22, ...
    [0.35 0.35 0.35],'filled', ...
    'MarkerFaceAlpha',0.45);

yline(ax,0,'k:');

plotGroupedLoss(ax,W,widthMasks, ...
    ridge,dLoss,cc(2,:));

xlabel(ax,'Current sail width (m)');
ylabel(ax,'Standardized squared-error difference');
title(ax,'(d) Error difference versus width');

box(ax,'on');

set(findall(gcf,'Type','axes'), ...
    'FontSize',11,'TickDir','out');

fprintf('\nDiagnostic complete. No results saved.\n');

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
function [cvR2,rmse,prediction] = ridgeBalancedLORO(X,y,ridge)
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
% Original A7 definition:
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

function printGroupedErrors(masks,labels,Y,E,ridge,dLoss,weights)

    fprintf(['%-15s %6s %6s %9s %9s %9s %9s ' ...
             '%10s %10s\n'], ...
        'Group','N','Ridges', ...
        'SnowSail','Snow30', ...
        'RMSEsail','RMSE30', ...
        'DeltaLoss','R2 contrib');

    for j = 1:numel(masks)

        q = masks{j};

        if ~any(q)
            continue
        end

        ids = unique(ridge(q));

        % Equal total ridge weight within each diagnostic group.

        r = ridge(q);
        w = zeros(nnz(q),1);

        for k = 1:numel(ids)

            z = r==ids(k);
            w(z) = 1/nnz(z);

        end

        w = w/sum(w);

        meanSnow = sum(w.*Y(q,:),1);

        groupRMSE = sqrt(sum(w.*E(q,:).^2,1));

        meanLoss = sum(w.*dLoss(q));

        % Contribution to the original full-sample R2 difference.
        % Contributions sum to R2(30m) - R2(sail).

        contribution = sum(weights(q).*dLoss(q));

        fprintf(['%-15s %6d %6d %9.2f %9.2f ' ...
                 '%9.2f %9.2f %+10.3f %+10.3f\n'], ...
            labels{j},nnz(q),numel(ids), ...
            meanSnow(1),meanSnow(2), ...
            groupRMSE(1),groupRMSE(2), ...
            meanLoss,contribution);

    end

end


function plotGroupedLoss(ax,x,masks,ridge,dLoss,color)

    xx = nan(numel(masks),1);
    yy = nan(numel(masks),1);

    for j = 1:numel(masks)

        q = masks{j};

        if ~any(q)
            continue
        end

        ids = unique(ridge(q));

        r = ridge(q);
        w = zeros(nnz(q),1);

        for k = 1:numel(ids)

            z = r==ids(k);
            w(z) = 1/nnz(z);

        end

        w = w/sum(w);

        xx(j) = sum(w.*x(q));
        yy(j) = sum(w.*dLoss(q));

    end

    good = isfinite(xx) & isfinite(yy);

    plot(ax,xx(good),yy(good),'-o', ...
        'Color',color, ...
        'LineWidth',2, ...
        'MarkerFaceColor',color, ...
        'MarkerSize',6);

end