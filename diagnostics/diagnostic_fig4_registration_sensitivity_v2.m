
function diagnostic_fig4_registration_sensitivity_v2()
% Along-ridge registration sensitivity of ALS-Magnaprobe validation.
%
% Investigates the uncertainty in transect position ALONG the ridge.
%
% Cross-ridge coordinates remain fixed:
%   dx = 0
%
% Entire Magnaprobe transects are displaced along the ridge:
%   dy = -15:0.25:15 m
%
% IMPORTANT:
% - Original registration selects the sail observations.
% - Sail boundaries are never recalculated.
% - Identical observations are evaluated within each test range.
% - Original registration is never optimized or changed.
% - No figures or data are saved.
%
% Uses same geometry, dates, snow density and hydrostatic
% correction as diagnostic_fig4_registration_sensitivity_v2.

P = project_paths();
root = P.root;

alsFile = fullfile(P.processed, ...
    'r1_als_aligned_rebuilt.mat');

assert(isfile(alsFile),'Missing: %s',alsFile);

A = load(alsFile, ...
    'fb_fr_aligned','t','h_mod','x_reg','y_reg');

baseDate = datetime(2019,11,12);

mpDate = datetime({ ...
    '08-Jan-2020'; ...
    '19-Jan-2020'; ...
    '21-Feb-2020'});

mpFiles = { ...
    fullfile(root,'data','Transect ridge', ...
    'FR1-1 20200108-PS122-2_19-107', ...
    'magna+gem2-transect-20200108_PS122-2_19-107_ridgeFR1.csv'); ...
    fullfile(root,'data','Transect ridge', ...
    'FR1-2 20200119-PS122-2_20-124', ...
    'magna+gem2-transect-20200119_PS122-2_20-124_ridgeFR1.csv'); ...
    fullfile(root,'data','Transect ridge', ...
    'FR1-3 20200221PS122-2_25-122', ...
    'magna+gem2-transect-20200221_PS122-2_25-122_ridgeFR1.csv')};

% Published/original registration
regX = [2.5 -1.0 2.5];
regY = [-2.5 0.0 2.0];

% ============================================================
% SETTINGS
% ============================================================

dyTest = -15:0.25:15;

% Nested sensitivity domains (m)
testRanges = [1 2 5 10 15];

nVisit = 3;
nRanges = numel(testRanges);
nShift = numel(dyTest);

% Position corresponding to original registration
iZero = find(abs(dyTest)<1e-10);

assert(numel(iZero)==1, ...
    'Original registration missing from shift grid.');

% ============================================================
% ALS BASELINE
% ============================================================

assert(numel(A.t)==12 && size(A.fb_fr_aligned,3)==12, ...
    'Expected the 12-survey ALS array.');

[hasBase,idxBase] = ismember(baseDate,A.t(:));

assert(hasBase,'Missing 12-Nov-2019 baseline.');

baseMap = A.fb_fr_aligned(:,:,idxBase);

% Original coordinate transformation
x1 = -365.314;
y1 = -259.354;

x2 = -416.316;
y2 = -309.855;

theta = -90-atand((y2-y1)/(x2-x1));

Rot = [cosd(theta) -sind(theta); ...
       sind(theta) cosd(theta)];

% Results
results = cell(nVisit,nRanges);

original = nan(nVisit,4);
originalN = nan(nVisit,1);

% ============================================================
% PROCESS THREE MAGNAPROBE TRANSECTS
% ============================================================

for i = 1:nVisit

    assert(isfile(mpFiles{i}), ...
        'Missing Magnaprobe CSV: %s',mpFiles{i});

    tab = readtable(mpFiles{i});

    xRaw = double(table2array(tab(:,4)));
    yRaw = double(table2array(tab(:,5)));
    mp = double(table2array(tab(:,6)));

    % Original coordinate transformation
    XY = [-yRaw(:)+x1, xRaw(:)+y1]*Rot';

    X0 = XY(:,1)+39+regX(i);
    Y0 = XY(:,2)+16+regY(i);

    % Nearest ALS survey
    [~,idx] = min(abs(A.t(:)-mpDate(i)));

    alsDate = A.t(idx);
    visitMap = A.fb_fr_aligned(:,:,idx);

    % Seasonal snow density
    snowYear = year(alsDate)-(month(alsDate)<8);

    rhoSnow = 239.78 + ...
        0.35*days(alsDate-datetime(snowYear,8,1));

    hydroFactor = 1024/(1024-rhoSnow);

    % Original dynamic sail boundaries
    [ys,xLeft,xRight] = sailEdges( ...
        A.x_reg,A.y_reg,visitMap,A.h_mod(idx));

    left = interp1(ys,xLeft,Y0,'linear',NaN);
    right = interp1(ys,xRight,Y0,'linear',NaN);

    leftBound = intersectEdge(X0,left,'left');
    rightBound = intersectEdge(X0,right,'right');

    % Original ALS samples
    fb0 = interp2(A.x_reg,A.y_reg,baseMap, ...
        X0,Y0,'linear',NaN);

    fb1 = interp2(A.x_reg,A.y_reg,visitMap, ...
        X0,Y0,'linear',NaN);

    % Select the original sail samples ONCE
    mask = X0>=leftBound & X0<=rightBound & ...
        isfinite(X0) & isfinite(Y0) & ...
        isfinite(mp) & ...
        isfinite(fb0) & isfinite(fb1);

    X = X0(mask);
    Y = Y0(mask);
    MP = mp(mask);

    assert(numel(unique(X))>=3, ...
        'FR1-%d: insufficient original observations.',i);

    originalALS = max(fb1(mask)-fb0(mask),0)*hydroFactor;

    original(i,:) = calculateMetrics(X,MP,originalALS);
    originalN(i) = numel(unique(X));

    % ========================================================
    % EVALUATE ALL ALONG-RIDGE POSITIONS
    % ========================================================

    ALS = nan(numel(X),nShift);

    for k = 1:nShift

        % NO cross-ridge displacement
        xx = X;

        % Only along-ridge displacement
        yy = Y+dyTest(k);

        f0 = interp2(A.x_reg,A.y_reg,baseMap, ...
            xx,yy,'linear',NaN);

        f1 = interp2(A.x_reg,A.y_reg,visitMap, ...
            xx,yy,'linear',NaN);

        ALS(:,k) = max(f1-f0,0)*hydroFactor;

    end

    % ========================================================
    % EVALUATE EACH DISPLACEMENT RANGE
    % ========================================================

    for j = 1:nRanges

        maxShift = testRanges(j);

        inRange = abs(dyTest)<=maxShift+1e-9;
        ids = find(inRange);

        % Common observations valid at every shift
        common = all(isfinite(ALS(:,ids)),2) & ...
                 isfinite(MP) & isfinite(X);

        Xfixed = X(common);
        MPfixed = MP(common);

        nFixed = numel(unique(Xfixed));

        if nFixed<3
            error('FR1-%d: insufficient common points.',i);
        end

        % Baseline using exactly the common subset
        reference = calculateMetrics( ...
            Xfixed,MPfixed,ALS(common,iZero));

        values = nan(numel(ids),4);

        for k = 1:numel(ids)

            values(k,:) = calculateMetrics( ...
                Xfixed,MPfixed,ALS(common,ids(k)));

        end

        results{i,j} = struct( ...
            'dy',dyTest(ids), ...
            'values',values, ...
            'reference',reference, ...
            'N',nFixed, ...
            'originalN',originalN(i), ...
            'date',alsDate);

    end

end

% ============================================================
% ORIGINAL VALIDATION RESULTS
% ============================================================

fprintf('\n============================================\n');
fprintf('ORIGINAL ALS-MAGNAPROBE REGISTRATION\n');
fprintf('============================================\n');

for i = 1:nVisit

    fprintf(['FR1-%d | N=%d | r=%.3f | ' ...
        'bias=%+.1f cm | RMSE=%.1f cm\n'], ...
        i,originalN(i),original(i,1), ...
        100*original(i,2),100*original(i,3));

end

% ============================================================
% SENSITIVITY RESULTS
% ============================================================

fprintf('\n============================================\n');
fprintf('ALONG-RIDGE POSITION SENSITIVITY\n');
fprintf('Cross-ridge position held fixed (dx = 0)\n');
fprintf('============================================\n');

metricNames = {'Pearson r','Bias','RMSE','Centered RMSE'};

for i = 1:nVisit

    fprintf('\n--------------------------------------------\n');
    fprintf('FR1-%d\n',i);
    fprintf('--------------------------------------------\n');

    for j = 1:nRanges

        q = results{i,j};

        V = q.values;
        ref = q.reference;

        delta = V-ref;

        % Convert dimensional metrics into cm
        V(:,2:4) = 100*V(:,2:4);
        ref(2:4) = 100*ref(2:4);
        delta(:,2:4) = 100*delta(:,2:4);

        fprintf('\nAlong-ridge shifts: +/-%.1f m\n', ...
            testRanges(j));

        fprintf('Fixed N: %d of %d original\n', ...
            q.N,q.originalN);

        fprintf('Number of shifts: %d\n',numel(q.dy));

        fprintf('Baseline: r=%.3f | bias=%+.1f cm | RMSE=%.1f cm\n', ...
            ref(1),ref(2),ref(3));

        for m = 1:4

            v = V(:,m);
            d = delta(:,m);

            if m==1
                unit = '';
                fmt = '%.3f';
            else
                unit = ' cm';
                fmt = '%.2f';
            end

            fprintf('\n%s\n',metricNames{m});

            fprintf(['  Absolute range: ' fmt ...
                ' to ' fmt '%s\n'], ...
                min(v),max(v),unit);

            fprintf(['  Change range: ' fmt ...
                ' to ' fmt '%s\n'], ...
                min(d),max(d),unit);

            fprintf(['  Median change: ' fmt '%s\n'], ...
                median(d),unit);

            fprintf(['  Maximum |change|: ' fmt '%s\n'], ...
                max(abs(d)),unit);

            fprintf(['  95th percentile |change|: ' ...
                fmt '%s\n'], ...
                percentile(abs(d),95),unit);

        end

        % Additional useful diagnostics
        fprintf('\nRegistration diagnostics:\n');

        [bestR,kBest] = max(V(:,1));

        fprintf('  Highest r = %.3f at dy=%+.2f m\n', ...
            bestR,q.dy(kBest));

        fprintf('  Improvement over baseline = %+.3f\n', ...
            bestR-ref(1));

        if all(V(:,2)<0)
            fprintf('  Bias remains NEGATIVE at every shift.\n');
        elseif all(V(:,2)>0)
            fprintf('  Bias remains POSITIVE at every shift.\n');
        else
            fprintf('  Bias changes sign within tested range.\n');
        end

    end
end

% ============================================================
% FIGURE 1: METRICS VS ALONG-RIDGE DISPLACEMENT
% ============================================================

% Show the full displacement range.
j = nRanges;

figure('Color','w', ...
    'Position',[50 50 1650 1150], ...
    'Name','Along-ridge registration sensitivity');

tl = tiledlayout(3,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

metricLabels = { ...
    'Pearson r', ...
    'Bias (cm)', ...
    'RMSE (cm)'};

for m = 1:3

    for i = 1:nVisit

        ax = nexttile(tl);
        hold(ax,'on');

        q = results{i,j};

        values = q.values(:,m);
        baseline = q.reference(m);

        if m>1
            values = 100*values;
            baseline = 100*baseline;
        end

        plot(ax,q.dy,values,'-', ...
            'Color',[0.10 0.35 0.75], ...
            'LineWidth',1.8);

        yline(ax,baseline,'k--', ...
            'LineWidth',1.1);

        plot(ax,0,baseline,'ko', ...
            'MarkerFaceColor','w', ...
            'MarkerSize',8, ...
            'LineWidth',1.5);

        xline(ax,0,':', ...
            'Color',[0.4 0.4 0.4]);

        % Mark +/-1 m sensitivity domain
        xline(ax,-1,':', ...
            'Color',[0.6 0.6 0.6]);

        xline(ax,1,':', ...
            'Color',[0.6 0.6 0.6]);

        xlabel(ax,'Along-ridge displacement (m)');
        ylabel(ax,metricLabels{m});

        title(ax,sprintf('FR1-%d | N=%d',i,q.N));

        xlim(ax,[-15 15]);

        set(ax,'FontSize',13,'LineWidth',1.1);
        box(ax,'on');
        grid(ax,'off');

    end
end

title(tl, ...
    'Sensitivity to assumed along-ridge transect position', ...
    'FontSize',18,'FontWeight','bold');

% ============================================================
% FIGURE 2: CHANGES RELATIVE TO ORIGINAL REGISTRATION
% ============================================================

figure('Color','w', ...
    'Position',[100 100 1650 1100], ...
    'Name','Along-ridge sensitivity relative to original');

tl = tiledlayout(3,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

deltaLabels = { ...
    'Change in Pearson r', ...
    'Change in bias (cm)', ...
    'Change in RMSE (cm)'};

for m = 1:3

    for i = 1:nVisit

        ax = nexttile(tl);
        hold(ax,'on');

        q = results{i,j};

        delta = q.values(:,m)-q.reference(m);

        if m>1
            delta = 100*delta;
        end

        plot(ax,q.dy,delta,'-', ...
            'Color',[0.12 0.45 0.70], ...
            'LineWidth',1.8);

        yline(ax,0,'k--','LineWidth',1);

        plot(ax,0,0,'ko', ...
            'MarkerFaceColor','w', ...
            'MarkerSize',8);

        xline(ax,-1,':', ...
            'Color',[0.6 0.6 0.6]);

        xline(ax,1,':', ...
            'Color',[0.6 0.6 0.6]);

        xlabel(ax,'Along-ridge displacement (m)');
        ylabel(ax,deltaLabels{m});

        title(ax,sprintf('FR1-%d',i));

        xlim(ax,[-15 15]);

        set(ax,'FontSize',13,'LineWidth',1.1);
        box(ax,'on');
        grid(ax,'off');

    end
end

title(tl, ...
    'Changes relative to original ALS registration', ...
    'FontSize',18,'FontWeight','bold');

fprintf('\nNo files were written.\n');

end

% ============================================================
% VALIDATION METRICS
% ============================================================

function out = calculateMetrics(x,mp,als)

out = nan(1,4);

valid = isfinite(x) & isfinite(mp) & isfinite(als);

x = x(valid);
mp = mp(valid);
als = als(valid);

if numel(x)<3
    return
end

[x,idx] = sort(x);

mp = mp(idx);
als = als(idx);

[xu,~,g] = unique(x);

mp = accumarray(g,mp,[], ...
    @(v)median(v,'omitnan'));

als = accumarray(g,als,[], ...
    @(v)median(v,'omitnan'));

if numel(xu)<3
    return
end

res = als-mp;

bias = mean(res,'omitnan');

rmse = sqrt(mean(res.^2,'omitnan'));

mp0 = mp-mean(mp,'omitnan');
als0 = als-mean(als,'omitnan');

r = NaN;

if std(mp0)>0 && std(als0)>0

    r = corr(mp0,als0,'Rows','complete');

end

crmse = sqrt(mean((als0-mp0).^2,'omitnan'));

out = [r,bias,rmse,crmse];

end

% ============================================================
% PERCENTILE
% ============================================================

function value = percentile(x,p)

x = sort(x(isfinite(x)));

if isempty(x)
    value = NaN;
    return
end

pos = 1+(numel(x)-1)*p/100;

lo = floor(pos);
hi = ceil(pos);

if lo==hi
    value = x(lo);
else
    value = x(lo)+(pos-lo)*(x(hi)-x(lo));
end

end

% ============================================================
% DYNAMIC SAIL BOUNDARIES
% ============================================================

function [yEdge,xLeft,xRight] = ...
    sailEdges(xGrid,yGrid,fb,modalFB)

[nY,nX] = size(fb);

xGrid = xGrid(:)';
xLeft = nan(nY,1);
xRight = nan(nY,1);

crestMask = xGrid>=-10 & xGrid<=10;

edgeThreshold = modalFB+0.45;

for j = 1:nY

    z = fb(j,:);
    zc = z;

    zc(~crestMask | ~isfinite(zc)) = -Inf;

    [peak,idx] = max(zc);

    if ~isfinite(peak) || ...
       peak<=modalFB+0.6 || ...
       peak<=edgeThreshold
        continue
    end

    L = idx;

    while L>1 && isfinite(z(L-1)) && ...
            z(L-1)>edgeThreshold
        L = L-1;
    end

    R = idx;

    while R<nX && isfinite(z(R+1)) && ...
            z(R+1)>edgeThreshold
        R = R+1;
    end

    if L<=1 || R>=nX || ...
       ~isfinite(z(L-1)) || ...
       ~isfinite(z(R+1)) || ...
       z(L-1)>edgeThreshold || ...
       z(R+1)>edgeThreshold
        continue
    end

    xLeft(j) = xGrid(L-1) + ...
        (edgeThreshold-z(L-1))* ...
        (xGrid(L)-xGrid(L-1))/ ...
        (z(L)-z(L-1));

    xRight(j) = xGrid(R) + ...
        (edgeThreshold-z(R))* ...
        (xGrid(R+1)-xGrid(R))/ ...
        (z(R+1)-z(R));

end

validL = isfinite(xLeft);
validR = isfinite(xRight);

xLeft = smooth(xLeft,5);
xRight = smooth(xRight,5);

xLeft(~validL) = NaN;
xRight(~validR) = NaN;

yEdge = yGrid(:);

end

% ============================================================
% TRANSECT-SAIL INTERSECTION
% ============================================================

function out = intersectEdge(xTransect,xEdge,side)

valid = isfinite(xTransect) & isfinite(xEdge);

x = xTransect(valid);
d = x-xEdge(valid);

out = NaN;

if numel(x)<2
    return
end

[x,order] = sort(x);
d = d(order);

crossing = find(d(1:end-1).*d(2:end)<=0);

if isempty(crossing)

    [~,j] = min(abs(d));
    out = x(j);
    return

end

if strcmpi(side,'left')
    j = crossing(1);
else
    j = crossing(end);
end

if d(j+1)~=d(j)

    out = x(j)-d(j)* ...
        (x(j+1)-x(j))/(d(j+1)-d(j));

else

    out = mean(x(j:j+1));

end

end
