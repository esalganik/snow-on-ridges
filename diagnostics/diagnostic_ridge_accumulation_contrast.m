% =========================================================
% DIAGNOSTIC - FYI VS SYI SNOW ACCUMULATION CONTRAST
%
% Reproduces the peak-scan profile selection of Fig. 5a.
%
% Separates:
%   - absolute snow accumulation within +/-15 m
%   - absolute flank accumulation
%   - outer-reference accumulation at |x| = 40-50 m
%   - background-relative accumulation anomalies
%   - initial sail geometry and observation duration
%
% INPUTS:
%   processed/ridge_width_corrected.mat
%   processed/ridge_statistics/R*_statistics.mat
%
% Read-only. Does not modify existing products.
% =========================================================

clear; clc; close all;

projectDir = fileparts(fileparts(mfilename('fullpath')));
processedDir = fullfile(projectDir,'processed');
ridgeDir = fullfile(processedDir,'ridge_statistics');

S = load(fullfile(processedDir, ...
    'ridge_width_corrected.mat'),'CorrectedObservations');

T = S.CorrectedObservations;

% =========================================================
% SETTINGS
% =========================================================

x = (-50:0.5:50)';

near = abs(x)<=15;
crest = abs(x)<=2;
flank = abs(x)>=3 & abs(x)<=7;

bg = abs(x)>=40 & abs(x)<=50;
bgL = x>=-50 & x<=-40;
bgR = x>=40 & x<=50;

labels = ["FYI H < 1 m", ...
          "FYI H >= 1 m", ...
          "SYI"];

colors = [0.16 0.46 0.74;
          0.83 0.42 0.23;
          0.26 0.55 0.34];

% =========================================================
% PREPARE TRACKED OBSERVATIONS
% =========================================================

if isdatetime(T.DateNum)
    T.ObservationDate = T.DateNum;
else
    T.ObservationDate = datetime(double(T.DateNum), ...
        'ConvertFrom','datenum');
end

T.ObservationDate = dateshift( ...
    T.ObservationDate,'start','day');

T.RidgeNumber = str2double( ...
    regexprep(string(T.RidgeID),'^[Rr]',''));

% Original spatial-profile QC
valid = logical(T.QCpass) & ...
    isfinite(T.H_A35_m) & ...
    isfinite(T.Snow30_cm) & ...
    ~isnat(T.ObservationDate);

T = T(valid,:);
T = sortrows(T,{'RidgeNumber','ObservationDate'});

ids = unique(T.RidgeNumber);
N = numel(ids);

assert(N==43,'Expected 43 tracked ridges.');

% =========================================================
% OUTPUT STORAGE
% =========================================================

P = nan(numel(x),N);

group = nan(N,1);

H0 = nan(N,1);
W0 = nan(N,1);
WH0 = nan(N,1);

firstDate = NaT(N,1);
peakDate = NaT(N,1);
duration = nan(N,1);

snow30 = nan(N,1);
snowCrest = nan(N,1);
snowFlank = nan(N,1);

background = nan(N,1);
backgroundLeft = nan(N,1);
backgroundRight = nan(N,1);

anomaly30 = nan(N,1);
anomalyFlank = nan(N,1);

% =========================================================
% RECONSTRUCT FIG. 5a PROFILES
% =========================================================

for ir = 1:N

    id = ids(ir);
    rr = T(T.RidgeNumber==id,:);

    ridgeFile = fullfile(ridgeDir, ...
        sprintf('R%d_statistics.mat',id));

    assert(isfile(ridgeFile), ...
        'Missing ridge statistics: %s',ridgeFile);

    A = load(ridgeFile, ...
        'hydro_profile','profile_limits');

    h = double(A.hydro_profile);
    limits = double(A.profile_limits(:));

    xn = linspace(limits(1),limits(2),size(h,2))';

    if xn(1)>x(1) || xn(end)<x(end)
        warning('R%d: insufficient profile range.',id);
        continue
    end

    k = double(rr.ScanIndex(:));

    validK = isfinite(k) & ...
        k==fix(k) & k>=1 & k<=size(h,1);

    rr = rr(validK,:);
    k = k(validK);

    Q = nan(numel(x),numel(k));

    for j = 1:numel(k)

        profile = h(k(j),:)';

        good = isfinite(profile) & isfinite(xn);

        if nnz(good)>2

            Q(:,j) = interp1( ...
                xn(good),profile(good), ...
                x,'linear',NaN)*100;

        end

    end

    % Same coverage requirement as Fig. 5a
    complete = mean(isfinite(Q),1)>=0.995;

    rr = rr(complete,:);
    Q = Q(:,complete);

    if isempty(Q)
        continue
    end

    % Same peak-scan selection as Fig. 5a
    [~,best] = max(double(rr.Snow30_cm));

    p = Q(:,best);

    if any(~isfinite(p))
        continue
    end

    % Initial geometry
    H0(ir) = double(rr.H_A35_m(1));
    W0(ir) = double(rr.W_min_m(1));
    WH0(ir) = double(rr.WH_min(1));

    % Ridge classification
    ice = string(rr.IceType(1));

    if ice=="SYI"

        group(ir) = 3;

    elseif ice=="FYI"

        if H0(ir)<1
            group(ir) = 1;
        else
            group(ir) = 2;
        end

    else

        continue

    end

    % Dates
    firstDate(ir) = rr.ObservationDate(1);
    peakDate(ir) = rr.ObservationDate(best);

    duration(ir) = days(peakDate(ir)-firstDate(ir));

    % Absolute accumulation profile
    P(:,ir) = p;

    snow30(ir)    = mean(p(near));
    snowCrest(ir) = mean(p(crest));
    snowFlank(ir) = mean(p(flank));

    % Outer-reference accumulation
    background(ir)      = mean(p(bg));
    backgroundLeft(ir)  = mean(p(bgL));
    backgroundRight(ir) = mean(p(bgR));

    % Background-relative anomalies
    anomaly30(ir) = snow30(ir)-background(ir);

    anomalyFlank(ir) = ...
        snowFlank(ir)-background(ir);

end

ok = all(isfinite(P),1)' & ...
    isfinite(group) & isfinite(background);

fprintf('\nComplete profiles: %d / %d\n',nnz(ok),N);

% =========================================================
% RIDGE-SPECIFIC RESULTS
% =========================================================

R = table(ids(ok), ...
    group(ok),H0(ok),W0(ok),WH0(ok), ...
    firstDate(ok),peakDate(ok),duration(ok), ...
    snow30(ok),snowCrest(ok),snowFlank(ok), ...
    background(ok),anomaly30(ok),anomalyFlank(ok), ...
    'VariableNames',{'RidgeID','Group', ...
    'H0_m','W0_m','WH0', ...
    'FirstDate','PeakDate','Duration_days', ...
    'Snow30_cm','Crest_cm','Flank_cm', ...
    'Background_cm','Anomaly30_cm','AnomalyFlank_cm'});

disp(R)

% =========================================================
% GROUP SUMMARY
% =========================================================

for g = 1:3

    q = ok & group==g;

    if ~any(q)
        continue
    end

    fprintf('\n========================================\n');
    fprintf('%s (N = %d)\n',char(labels(g)),nnz(q));
    fprintf('========================================\n');

    fprintf('Initial height:          %.2f m\n',mean(H0(q)));
    fprintf('Initial width:           %.2f m\n',mean(W0(q)));
    fprintf('Initial W/H:             %.2f\n',mean(WH0(q)));

    fprintf('Mean first date:         %s\n', ...
        datestr(mean(datenum(firstDate(q))),'dd-mmm-yyyy'));

    fprintf('Mean peak date:          %s\n', ...
        datestr(mean(datenum(peakDate(q))),'dd-mmm-yyyy'));

    fprintf('Mean duration to peak:   %.1f days\n', ...
        mean(duration(q)));

    fprintf('\nABSOLUTE ACCUMULATION\n');

    fprintf('30 m neighborhood:       %.2f cm\n',mean(snow30(q)));
    fprintf('Crest (+/-2 m):          %.2f cm\n',mean(snowCrest(q)));
    fprintf('Flanks (3-7 m):          %.2f cm\n',mean(snowFlank(q)));

    fprintf('\nOUTER REFERENCE\n');

    fprintf('Both sides (40-50 m):    %.2f cm\n',mean(background(q)));
    fprintf('Negative side:           %.2f cm\n',mean(backgroundLeft(q)));
    fprintf('Positive side:           %.2f cm\n',mean(backgroundRight(q)));

    fprintf('\nBACKGROUND-RELATIVE ACCUMULATION\n');

    fprintf('30 m anomaly:            %.2f cm\n',mean(anomaly30(q)));
    fprintf('Flank anomaly:           %.2f cm\n',mean(anomalyFlank(q)));

end

% =========================================================
% DECOMPOSE FYI-SYI CONTRAST
% =========================================================

qF = ok & group==2;
qS = ok & group==3;

if any(qF) && any(qS)

    dNear = mean(snow30(qF))-mean(snow30(qS));

    dBg = mean(background(qF))-mean(background(qS));

    dAnom = mean(anomaly30(qF))-mean(anomaly30(qS));

    fprintf('\n========================================\n');
    fprintf('TALL FYI MINUS SYI: CONTRAST DECOMPOSITION\n');
    fprintf('========================================\n');

    fprintf('Absolute 30 m accumulation difference: %+.2f cm\n',dNear);
    fprintf('Outer-reference difference:            %+.2f cm\n',dBg);
    fprintf('Background-relative anomaly difference:%+.2f cm\n',dAnom);

    fprintf('Check (dNear - dBg):                    %+.2f cm\n', ...
        dNear-dBg);

end

% =========================================================
% DIAGNOSTIC FIGURE
% =========================================================

figure('Color','w','Position',[100 100 1100 750]);

tl = tiledlayout(2,2, ...
    'TileSpacing','compact','Padding','compact');

% (a) Absolute accumulation profiles
ax = nexttile(tl);
hold(ax,'on');

for g = 1:3

    q = ok & group==g;

    plot(ax,x,mean(P(:,q),2), ...
        'Color',colors(g,:), ...
        'LineWidth',2, ...
        'DisplayName',labels(g));

    yline(ax,mean(background(q)),'--', ...
        'Color',colors(g,:), ...
        'HandleVisibility','off');

end

xline(ax,-15,':','HandleVisibility','off');
xline(ax,15,':','HandleVisibility','off');

xlabel(ax,'Distance from crest (m)');
ylabel(ax,'Snow accumulation (cm)');
title(ax,'(a) Absolute accumulation');
xlim(ax,[-50 50]);
legend(ax,'Location','best','Box','off');
box(ax,'on');

% (b) Background-relative profiles
ax = nexttile(tl);
hold(ax,'on');

for g = 1:3

    q = ok & group==g;

    PA = P(:,q)-background(q)';

    plot(ax,x,mean(PA,2), ...
        'Color',colors(g,:), ...
        'LineWidth',2, ...
        'DisplayName',labels(g));

end

yline(ax,0,':','HandleVisibility','off');
xline(ax,-15,':','HandleVisibility','off');
xline(ax,15,':','HandleVisibility','off');

xlabel(ax,'Distance from crest (m)');
ylabel(ax,'Accumulation anomaly (cm)');
title(ax,'(b) Background-relative accumulation');
xlim(ax,[-50 50]);
box(ax,'on');

% (c) Initial sail height versus anomaly
ax = nexttile(tl);
hold(ax,'on');

for g = 1:3

    q = ok & group==g;

    scatter(ax,H0(q),anomaly30(q), ...
        45,colors(g,:),'filled');

end

xlabel(ax,'Initial sail height (m)');
ylabel(ax,'30 m accumulation anomaly (cm)');
title(ax,'(c) Initial sail height');
box(ax,'on');

% (d) Background accumulation versus duration
ax = nexttile(tl);
hold(ax,'on');

for g = 1:3

    q = ok & group==g;

    scatter(ax,duration(q),background(q), ...
        45,colors(g,:),'filled');

end

xlabel(ax,'Observation duration to peak (days)');
ylabel(ax,'Outer-reference accumulation (cm)');
title(ax,'(d) Background accumulation');
box(ax,'on');

set(findall(gcf,'Type','axes'), ...
    'FontSize',11,'TickDir','out');