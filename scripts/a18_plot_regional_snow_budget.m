
% =========================================================
% A18 - FIGURE 7: REGIONAL RIDGE SNOW ACCUMULATION
%
% Four-panel analysis of ridge-associated snow accumulation.
%
% PANEL A:
%   A60 signed-distance snow anomaly from tracked ridges.
%   One actual peak-accumulation scan per ridge.
%   Background reference at |x| = 40-50 m.
%   1000 independent-ridge bootstrap repetitions.
%
% PANELS B-D:
%   Use A17 SAVED regional predictions.
%   No recalculation of regional snow model.
%
% INPUTS:
%   A06: processed/ridge_statistics/R*_statistics.mat
%   A10: processed/ridge_width_corrected.mat
%   A17: processed/regional/regional_snow_predictions.mat
%
% OUTPUT:
%   figures/Fig7_snow_budget.png
%
% =========================================================

clear; close all;

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

processedDir = fullfile(projectDir,'processed');

ridgeDir = fullfile( ...
    processedDir,'ridge_statistics');

trackedFile = fullfile( ...
    processedDir,'ridge_width_corrected.mat');

regionalFile = fullfile( ...
    processedDir,'regional', ...
    'regional_snow_predictions.mat');

figureDir = fullfile(projectDir,'figures');

figureFile = fullfile( ...
    figureDir,'Fig7_snow_budget.png');

assert(isfile(trackedFile), ...
    'Missing A10 tracked-ridge dataset.');

assert(isfile(regionalFile), ...
    'Missing A17 regional predictions.');

assert(isfolder(ridgeDir), ...
    'Missing reproduced A06 ridge statistics folder.');

if ~isfolder(figureDir)
    mkdir(figureDir);
end

% =========================================================
% SETTINGS - ORIGINAL A23 / A60
% =========================================================

initialHeightThreshold_m = 1.0;

profileStep_m = 0.5;

profileX_m = (-50:profileStep_m:50)';

backgroundRange_m = [40 50];

minimumProfileCoverage = 0.995;

bootstrapN = 1000;

randomSeed = 60;

showX_m = [-25 25];

season0 = datetime(2019,10,1);

% Original color scheme
blue   = [0.16 0.46 0.74];
orange = [0.83 0.42 0.23];
green  = [0.26 0.55 0.34];

dark = [0.10 0.10 0.10];

groupColors = [blue;orange;green];
groupLineStyles = {'-','--','-.'};

groupLabels = { ...
    'FYI, initial H < 1 m', ...
    'FYI, initial H >= 1 m', ...
    'SYI'};

regionalGroupLabels = { ...
    'FYI, H < 1 m', ...
    'FYI, H >= 1 m', ...
    'SYI'};

% =========================================================
% LOAD A17 REGIONAL PREDICTIONS
% =========================================================

fprintf('\n====================================================\n');
fprintf('A18 - REPRODUCE FIGURE 6\n');
fprintf('====================================================\n');

A = load(regionalFile);

requiredA17 = { ...
    'scanDates', ...
    'snow_sup', ...
    'frac_sup', ...
    'E_sup', ...
    'snow_mean_all_sup', ...
    'frac_tot_sup', ...
    'E_tot_sup'};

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

% Original A60 QC cohort.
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
% RECONSTRUCT ORIGINAL A60 PEAK-SCAN PROFILES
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

    % Require at least 99.5% spatial coverage,
    % following original A60 settings.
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
% ORIGINAL A60 INDEPENDENT-RIDGE BOOTSTRAP
%
% One physical ridge is the sampling unit.
% Same fixed seed and number of bootstrap repetitions.
% =========================================================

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

% =========================================================
% FIGURE 7
% =========================================================

fig = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[3 3 23.0 15.5], ...
    'Name','Regional ridge snow accumulation');

tl = tiledlayout( ...
    fig,2,2, ...
    'TileSpacing','compact', ...
    'Padding','compact');

% =========================================================
% PANEL (a): TRACKED SNOW ANOMALY
% =========================================================

ax1 = nexttile(tl,1);

hold(ax1,'on');
box(ax1,'on');

hProfile = gobjects(1,3);

for g = 1:3

    c = groupColors(g,:);

    patch(ax1, ...
        [x;flipud(x)], ...
        [alo(:,g);flipud(ahi(:,g))], ...
        c, ...
        'FaceAlpha',0.10, ...
        'EdgeColor','none', ...
        'HandleVisibility','off');

    hProfile(g) = plot( ...
        ax1,x,anom(:,g),groupLineStyles{g}, ...
        'Color',c, ...
        'LineWidth',1.7, ...
        'DisplayName',sprintf( ...
        '%s (n=%d)', ...
        groupLabels{g},counts(g)));

end

yline(ax1,0,'-', ...
    'Color',[0.6 0.6 0.6], ...
    'LineWidth',0.7, ...
    'HandleVisibility','off');

xline(ax1,-15,':', ...
    'Color',[0.65 0.65 0.65], ...
    'HandleVisibility','off');

xline(ax1,15,':', ...
    'Color',[0.65 0.65 0.65], ...
    'HandleVisibility','off');

xlim(ax1,showX_m);

ax1.XTick = -20:10:20;

ylim(ax1,[-15 75]);

ylabel(ax1,'Snow anomaly (cm)');

xlabel(ax1,'Distance from crest (m)');

title(ax1, ...
    'Snow accumulation relative to background', ...
    'FontWeight','normal');

legend(ax1,hProfile, ...
    'Location','northwest', ...
    'FontSize',8, ...
    'Box','off');

% =========================================================
% PANEL (b): REGIONAL MEAN SNOW ACCUMULATION
% =========================================================

ax2 = nexttile(tl,2);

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
    'FontSize',8, ...
    'Box','off');

% =========================================================
% PANEL (c): NOMINAL 30-M COVERAGE
% =========================================================

ax3 = nexttile(tl,3);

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
    'FontSize',8, ...
    'Box','off');

% =========================================================
% PANEL (d): REGIONAL-EQUIVALENT SNOW
% =========================================================

ax4 = nexttile(tl,4);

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
    'Regional-equivalent snow accumulation', ...
    'FontWeight','normal');

% =========================================================
% COMMON MANUSCRIPT FORMATTING
% =========================================================

axesAll = [ax1 ax2 ax3 ax4];

for ax = axesAll

    set(ax, ...
        'FontName','Arial', ...
        'FontSize',9, ...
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

for ax = [ax2 ax3 ax4]

    ax.XTick = monthTicks;

    xtickformat(ax,'MMM');

    xlim(ax, ...
        [datetime(2019,10,1) ...
         datetime(2020,5,15)]);

end

xlabel(ax2,'Date');
xlabel(ax3,'Date');
xlabel(ax4,'Date');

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
        'FontSize',9, ...
        'Clipping','off', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');

end

% =========================================================
% SAVE FIGURE
% =========================================================

exportgraphics( ...
    fig,figureFile, ...
    'Resolution',300, ...
    'BackgroundColor','white');

fprintf('\n====================================================\n');
fprintf('A18 - FIGURE 6 COMPLETED\n');
fprintf('====================================================\n');

fprintf('Tracked ridge profiles: %d\n',numel(ids));

fprintf('FYI initial H <1 m:  %d\n',counts(1));
fprintf('FYI initial H >=1 m: %d\n',counts(2));
fprintf('SYI:                 %d\n',counts(3));

fprintf('\nRegional May 2020:\n');

fprintf('  Snow:     %.2f cm\n', ...
    snow_mean_all_sup(end));

fprintf('  Coverage: %.1f %%\n', ...
    100*frac_tot_sup(end));

fprintf('  Equivalent: %.2f cm\n', ...
    E_tot_sup(end));

fprintf('\nSaved figure:\n%s\n',figureFile);