function diagnostic_fig7a_profile_selection()
% DIAGNOSTIC_FIG7A_PROFILE_SELECTION Compare three representations of Fig. 7a.
% Plot only: no files, MAT products, CSVs or PNGs are written.
% Uses the same A06/A10 data, 0.5 m grid, 99.5% coverage, outer
% reference (|x| = 40-50 m), height classes, and ridge bootstrap as A18.
% A: peak Snow30_cm survey per ridge (current Fig. 7a)
% B: last valid survey per ridge
% C: temporal mean of all valid profiles per ridge (ridge-balanced)

root = fileparts(fileparts(mfilename('fullpath')));
trackedFile = fullfile(root,'processed','ridge_width_corrected.mat');
ridgeDir = fullfile(root,'processed','ridge_statistics');
assert(isfile(trackedFile),'Missing tracked ridge table: %s',trackedFile);
assert(isfolder(ridgeDir),'Missing ridge profiles: %s',ridgeDir);

x = (-50:0.5:50)';
nx = numel(x);
bg = abs(x)>=40 & abs(x)<=50;
coverageMin = 0.995;
bootstrapN = 1000;
showX = [-25 25];
colors = [0.16 0.46 0.74; 0.83 0.42 0.23; 0.26 0.55 0.34];
groupNames = {'FYI, initial H < 1 m','FYI, initial H >= 1 m','SYI'};

B = load(trackedFile,'CorrectedObservations');
assert(isfield(B,'CorrectedObservations'),'Missing CorrectedObservations');
T = B.CorrectedObservations;
required = {'RidgeID','ScanIndex','IceType','H_A35_m','QCpass','Snow30_cm'};
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Tracked-ridge table lacks required columns');
if ismember('DateNum',T.Properties.VariableNames)
    d = T.DateNum;
elseif ismember('Date',T.Properties.VariableNames)
    d = T.Date;
else
    error('Tracked-ridge table lacks DateNum/Date');
end
if ~isdatetime(d)
    d = datetime(double(d),'ConvertFrom','datenum');
end
T.ObservationDate = dateshift(d,'start','day');

ridgeLabels = string(T.RidgeID);
ridgeNumber = nan(height(T),1);
for j = 1:height(T)
    label = char(strtrim(ridgeLabels(j)));
    if ~isempty(label) && (label(1)=='R' || label(1)=='r')
        label = label(2:end);
    end
    ridgeNumber(j) = str2double(label);
end
assert(all(isfinite(ridgeNumber)),'Could not parse ridge IDs');
T.RidgeNumber = ridgeNumber;
valid = logical(T.QCpass) & isfinite(double(T.H_A35_m)) & ...
    isfinite(double(T.Snow30_cm)) & ~isnat(T.ObservationDate);
T = sortrows(T(valid,:),{'RidgeNumber','ObservationDate'});
ids = unique(T.RidgeNumber);
assert(numel(ids)==43,'Expected 43 tracked ridges, found %d',numel(ids));

% Each column is one ridge, regardless of how many valid observations it has.
P = nan(nx,numel(ids),3);
group = nan(1,numel(ids));
nScans = zeros(1,numel(ids));
peakDate = NaT(1,numel(ids));
lastDate = NaT(1,numel(ids));
for ir = 1:numel(ids)
    id = ids(ir);
    rr = T(T.RidgeNumber==id,:);
    src = fullfile(ridgeDir,sprintf('R%d_statistics.mat',id));
    if ~isfile(src)
        warning('R%d missing statistics',id);
        continue
    end
    S = load(src,'hydro_profile','profile_limits');
    if ~isfield(S,'hydro_profile') || ~isfield(S,'profile_limits')
        warning('R%d missing hydrostatic profiles',id);
        continue
    end
    h = double(S.hydro_profile);
    lim = double(S.profile_limits(:));
    if numel(lim)<2 || size(h,2)<3
        continue
    end
    xn = linspace(lim(1),lim(2),size(h,2))';
    if any(diff(xn)<=0) || xn(1)>x(1) || xn(end)<x(end)
        continue
    end
    k = double(rr.ScanIndex(:));
    validK = isfinite(k) & k==fix(k) & k>=1 & k<=size(h,1);
    rr = rr(validK,:);
    k = k(validK);
    if isempty(k), continue; end
    Q = nan(nx,numel(k));
    for j = 1:numel(k)
        y = h(k(j),:)';
        good = isfinite(y) & isfinite(xn);
        if nnz(good)>2
            Q(:,j) = interp1(xn(good),y(good),x,'linear',NaN)*100;
        end
    end
    keep = mean(isfinite(Q),1)>=coverageMin;
    rr = rr(keep,:);
    Q = Q(:,keep);
    if isempty(Q), continue; end
    % Exact A18 peak selection: choose maximum Snow30 BEFORE requiring
    % full spatial coverage of the selected profile.
    [~,peakOriginal] = max(double(rr.Snow30_cm));
    if any(~isfinite(Q(:,peakOriginal))), continue; end
    peakProfile = Q(:,peakOriginal);
    peakObsDate = rr.ObservationDate(peakOriginal);
    % For a fair comparison, use only fully complete scans in the other
    % two methods. The original peak stays unchanged.
    complete = all(isfinite(Q),1);
    rr = rr(complete,:);
    Q = Q(:,complete);
    if isempty(Q), continue; end
    ice = string(rr.IceType(1));
    if any(string(rr.IceType)~=ice), continue; end
    if ice=="SYI"
        g = 3;
    elseif ice=="FYI"
        if double(rr.H_A35_m(1))<1
            g = 1;
        else
            g = 2;
        end
    else
        continue
    end
    [~,il] = max(rr.ObservationDate);
    % Each scan anomaly uses its own 40-50 m reference, before averaging.
    anomalies = Q - mean(Q(bg,:),1);
    P(:,ir,1) = peakProfile - mean(peakProfile(bg));
    P(:,ir,2) = anomalies(:,il);
    P(:,ir,3) = mean(anomalies,2);
    group(ir) = g;
    nScans(ir) = size(Q,2);
    peakDate(ir) = peakObsDate;
    lastDate(ir) = rr.ObservationDate(il);
end

names = {'Peak-accumulation scan','Last valid scan','Temporal mean per ridge'};
figure('Color','w','Units','centimeters','Position',[2 3 31 11], ...
       'Name','Figure 7a - profile selection diagnostic');
t = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
rng(60);
for m = 1:3
    ax = nexttile(t,m); hold(ax,'on'); box(ax,'on');
    for g = 1:3
        q = find(group==g & all(isfinite(P(:,:,m)),1));
        n = numel(q);
        if n==0, continue; end
        Y = P(:,q,m);
        mu = mean(Y,2);
        boots = nan(nx,bootstrapN);
        for ib = 1:bootstrapN
            take = randi(n,[1 n]);
            boots(:,ib) = mean(Y(:,take),2);
        end
        lo = prctile(boots,2.5,2);
        hi = prctile(boots,97.5,2);
        patch(ax,[x;flipud(x)],[lo;flipud(hi)],colors(g,:), ...
            'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
        plot(ax,x,mu,'Color',colors(g,:),'LineWidth',1.7, ...
            'DisplayName',sprintf('%s (n=%d)',groupNames{g},n));
        fprintf('%s | %s: n=%d, mean scans/ridge=%.1f\n', ...
            names{m},groupNames{g},n,mean(nScans(q)));
    end
    yline(ax,0,'-','Color',[0.6 0.6 0.6],'HandleVisibility','off');
    xline(ax,-15,':','Color',[0.65 0.65 0.65],'HandleVisibility','off');
    xline(ax,15,':','Color',[0.65 0.65 0.65],'HandleVisibility','off');
    xlim(ax,showX); xticks(ax,-20:10:20);
    ylim(ax,[-15 75]);
    xlabel(ax,'Distance from crest (m)');
    if m==1, ylabel(ax,'Snow accumulation anomaly (cm)'); end
    title(ax,names{m},'FontWeight','normal');
    set(ax,'FontName','Arial','FontSize',9,'TickDir','in', ...
        'XGrid','off','YGrid','off','Layer','top');
    if m==1, legend(ax,'Location','northwest','Box','off','FontSize',7); end
end
title(t,'Figure 7a diagnostic: three ridge-balanced profile selections', ...
    'FontWeight','normal');
fprintf('No files saved.\n');
end
