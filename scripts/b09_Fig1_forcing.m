% A53 - MOSAiC ENVIRONMENTAL CONDITIONS, AUG 2019 - MAY 2020
% Six-panel manuscript figure

projectDir = fileparts(fileparts(mfilename('fullpath')));
p = fullfile(projectDir,'processed');

dailyDates = (datetime(2019,8,1):days(1):datetime(2020,5,31))';

% Color logic:
% black = local / in situ / local survey
% blue  = larger-scale / satellite / model / reanalysis
black = [0.10 0.10 0.10];
blue  = [0.15 0.40 0.70];
lightBlue = [0.55 0.70 0.90];
shadeGray = [0.80 0.80 0.80];

% =========================================================
% LOAD PREPARED DATA
% =========================================================

P = load(fullfile(p,'A8_CARRA2_MOSAiC_daily_precipitation.mat'));
S = load(fullfile(p,'A53_snow_depth_for_environmental_figure.mat'));
C = load(fullfile(p,'A51_CS2_MOSAiC_129km_processed.mat'));
T = load(fullfile(p,'A52_Polarstern_air_temperature_legs1_3_processed.mat'));
R = load(fullfile(p,'A56_CARRA2_Polarstern_temperature_2019_2020.mat'));
A = load(fullfile(p,'A57_ALS_regional_freeboard_masked.mat'));
I = load(fullfile(projectDir,'processed','IS2','ATL20_MOSAiC_daily_radius_sensitivity.mat'));

IS2 = I.Result;

Snow = S.SnowFig;
CS2 = C.CS2;
Polarstern = T.Polarstern;
CARRA2 = R.CARRA2;
ALS = A.ALS;

% =========================================================
% CUMULATIVE PRECIPITATION - ORIGINAL A53 METHOD
% =========================================================

[found,idx] = ismember(dailyDates,noZone(P.allDates));
carraDaily = nan(size(dailyDates));
carraDaily(found) = P.solidMM(idx(found));

firstCarra = find(isfinite(carraDaily),1);
carraCumulative = cumsum(max(0,fillmissing(carraDaily,'constant',0)));
carraCumulative(1:firstCarra-1) = NaN;

K = readmatrix(fullfile(projectDir,'data','precipitation_ARM_Matrosov_3h.csv'));
valid = all(isfinite(K(:,1:4)),2) & ...
    K(:,1)>=2019 & K(:,1)<=2020 & ...
    K(:,2)>=1 & K(:,2)<=12 & ...
    K(:,3)>=1 & K(:,3)<=31 & ...
    K(:,4)>=0 & K(:,4)<=23;
K = K(valid,:);

kt = datetime(K(:,1),K(:,2),K(:,3),K(:,4),0,0);
kv = K(:,7);
kv(kv<=-999 | ~isfinite(kv)) = NaN;

kazrDaily = nan(size(dailyDates));
for d = 1:numel(dailyDates)
    use = dateshift(kt,'start','day') == dailyDates(d);
    h = K(use,4);
    v = kv(use);
    if numel(h)==8 && isequal(sort(h(:)),(0:3:21)') && all(isfinite(v))
        kazrDaily(d) = sum(v);
    end
end

firstKazr = find(isfinite(kazrDaily) & isfinite(carraDaily),1);
lastKazr = find(isfinite(kazrDaily),1,'last');

kazrCumulative = nan(size(dailyDates));
kazrCumulative(firstKazr) = carraCumulative(firstKazr);

for d = firstKazr+1:lastKazr
    kazrCumulative(d) = kazrCumulative(d-1);
    if isfinite(kazrDaily(d))
        kazrCumulative(d) = kazrCumulative(d) + max(0,kazrDaily(d));
    end
end

% =========================================================
% IMB ICE THICKNESS - ORIGINAL FIVE-DAY PAIRED MEAN
% =========================================================

B = load(fullfile(p,'A13_IMB_snow_ice_processed.mat'), ...
    'imbTime','buoyIceCM','iceIncluded');

imbDay = dateshift(noZone(B.imbTime),'start','day');
iceCM = double(B.buoyIceCM);
iceCM(~logical(B.iceIncluded(:)),:) = NaN;
iceCM(~isfinite(iceCM) | iceCM<=0) = NaN;

iceDaily = nan(size(iceCM,1),numel(dailyDates));
for d = 1:numel(dailyDates)
    use = imbDay == dailyDates(d);
    if any(use)
        iceDaily(:,d) = mean(iceCM(:,use),2,'omitnan')/100;
    end
end

iceKnots = (dailyDates(1):days(5):dailyDates(end))';
[~,knotDay] = ismember(iceKnots,dailyDates);
firstKnot = find(sum(isfinite(iceDaily(:,knotDay)),1)>=5,1);

iceKnotMean = nan(numel(iceKnots),1);
iceKnotMean(firstKnot) = mean(iceDaily(:,knotDay(firstKnot)),'omitnan');

for k = firstKnot:numel(iceKnots)-1
    before = iceDaily(:,knotDay(k));
    after = iceDaily(:,knotDay(k+1));
    pair = isfinite(before) & isfinite(after);
    changes = after(pair) - before(pair);
    changes = changes(isfinite(changes) & abs(changes)<=0.30);

    if numel(changes)>=5 && isfinite(iceKnotMean(k))
        iceKnotMean(k+1) = iceKnotMean(k) + mean(changes);
    end
end

imbIceMean = nan(size(dailyDates));
imbIceMean(knotDay(firstKnot)) = iceKnotMean(firstKnot);

for k = firstKnot:numel(iceKnots)-1
    if isfinite(iceKnotMean(k)) && isfinite(iceKnotMean(k+1))
        ii = knotDay(k):knotDay(k+1);
        imbIceMean(ii) = linspace(iceKnotMean(k),iceKnotMean(k+1),numel(ii));
    end
end

% =========================================================
% REMOVE EXTRAPOLATED SNOW SERIES
% =========================================================

% KuLa: use original 2019-2020 monthly product values from corrected b04.
% The legacy daily-grid kulaCm contains only seven isolated anchors,
% which MATLAB cannot draw as a line. Plot monthly dates/values directly.
assert(isfield(Snow,'kulaMonthlyDates') && isfield(Snow,'kulaMonthlyCm'), ...
    ['Snow cache has no monthly KuLa fields. Run corrected ' ...
     'b04_snow_depth.m to regenerate A53_snow_depth_for_environmental_figure.mat.']);
kulaDates = noZone(Snow.kulaMonthlyDates);
kula = double(Snow.kulaMonthlyCm(:));
assert(numel(kulaDates)==numel(kula) && numel(kula)==7, ...
    'Expected seven monthly KuLa values (October 2019-April 2020).');
assert(all(isfinite(kula)) && all(diff(kulaDates)>days(0)), ...
    'KuLa monthly dates/values invalid.');

smp = double(Snow.smpCm(:));
smp(logical(Snow.smpEstimated(:))) = NaN;

% =========================================================
% FIGURE 1 - NUMERICAL CONSISTENCY CHECKS
% =========================================================

fprintf('\n============================================\n');
fprintf('A53 - FIGURE 1 DATA CHECKS\n');
fprintf('============================================\n');

% ALS regional mean snow-surface freeboard
alsDates = noZone(ALS.Date);
alsFB = double(ALS.MeanAll_m(:));

q = find(isfinite(alsFB) & ~isnat(alsDates));

fprintf('\nALS SNOW-SURFACE FREEBOARD\n');
fprintf('Valid surveys: %d\n',numel(q));

if ~isempty(q)
    [~,ord] = sort(alsDates(q));
    q = q(ord);

    fprintf('First: %s, %.3f m\n', ...
        datestr(alsDates(q(1)),'dd mmm yyyy'),alsFB(q(1)));
    fprintf('Last:  %s, %.3f m\n', ...
        datestr(alsDates(q(end)),'dd mmm yyyy'),alsFB(q(end)));
end

% NSIDC multiyear ice fraction
csDates = noZone(CS2.Date);
myi = double(CS2.IceType(:));

q = find(isfinite(myi) & ~isnat(csDates));

fprintf('\nNSIDC MULTIYEAR ICE FRACTION\n');
fprintf('Valid observations: %d\n',numel(q));

if ~isempty(q)
    [~,ord] = sort(csDates(q));
    q = q(ord);

    fprintf('First: %s, %.3f\n', ...
        datestr(csDates(q(1)),'dd mmm yyyy'),myi(q(1)));
    fprintf('Last:  %s, %.3f\n', ...
        datestr(csDates(q(end)),'dd mmm yyyy'),myi(q(end)));
    fprintf('Range: %.3f to %.3f\n',min(myi(q)),max(myi(q)));

    assert(all(myi(q)>=0 & myi(q)<=1), ...
        'NSIDC ice-type values are outside the 0-1 range.');
end

% In-situ snow-depth coverage
studyDates = noZone(Snow.studyDates);

fprintf('\nIN-SITU SNOW DEPTH\n');

names = {'IMB','SMP'};
values = {double(Snow.imbCm(:)),smp};

for k = 1:2
    v = values{k};
    q = find(isfinite(v) & ~isnat(studyDates));

    fprintf('%s: %d valid observations\n',names{k},numel(q));

    if ~isempty(q)
        [~,ord] = sort(studyDates(q));
        q = q(ord);

        fprintf('  First: %s, %.2f cm\n', ...
            datestr(studyDates(q(1)),'dd mmm yyyy'),v(q(1)));
        fprintf('  Last:  %s, %.2f cm\n', ...
            datestr(studyDates(q(end)),'dd mmm yyyy'),v(q(end)));
    end
end

fprintf('\n============================================\n');
fprintf('A53 DATA CHECKS COMPLETED\n');
fprintf('============================================\n');

% =========================================================
% SIX-PANEL FIGURE
% =========================================================

fig = figure('Color','w','Position',[80 50 1500 1150]);
tiledlayout(3,2,'TileSpacing','compact','Padding','compact');
ax = gobjects(6,1);

% (a) Air temperature
ax(1) = nexttile; hold on
td = noZone(Polarstern.Date);
temp = Polarstern.AirTemp7day_C;
temp(td < datetime(2019,10,4)) = NaN;

plot(td,temp,'-','Color',black,'LineWidth',2, ...
    'DisplayName','Polarstern (7-day mean)');
plot(noZone(CARRA2.Date),CARRA2.AirTemp7day_C,'-','Color',blue, ...
    'LineWidth',1.5,'DisplayName','CARRA2 2-m (7-day mean)');
yline(0,'--','Color',[0.75 0.75 0.75],'HandleVisibility','off');
ylabel('Air temperature (°C)')
ylim([-40 5])
legend('Location','southwest','Box','off')

% (b) Snow depth
ax(2) = nexttile; hold on
plot(noZone(Snow.modelDates),Snow.merraCm,'-','Color',blue, ...
    'LineWidth',1.6,'DisplayName','SMLG MERRA-2');
plot(noZone(Snow.modelDates),Snow.eraCm,'--','Color',blue, ...
    'LineWidth',1.6,'DisplayName','SMLG ERA5');
plot(kulaDates,kula,'-.o','Color',blue, ...
    'LineWidth',1.8,'MarkerSize',3.5, ...
    'DisplayName','KuLa');
plot(noZone(Snow.studyDates),Snow.imbCm,'-','Color',black, ...
    'LineWidth',2,'DisplayName','IMBs (non-ridge)');
plot(noZone(Snow.studyDates),smp,'--','Color',black, ...
    'LineWidth',2,'DisplayName','SMP (non-ridge)');
ylabel('Snow depth (cm)')
ylim([0 30])
legend('Location','northwest','NumColumns',2,'Box','off')

% (c) Cumulative precipitation
ax(3) = nexttile; hold on
plot(dailyDates,kazrCumulative,'-','Color',black,'LineWidth',2, ...
    'DisplayName','KAZR');
plot(dailyDates,carraCumulative,'-','Color',blue,'LineWidth',1.5, ...
    'DisplayName','CARRA2 solid precipitation');
ylabel('Cumulative precipitation (mm w.e.)')
legend('Location','northwest','Box','off')


% (d) Freeboard
ax(4) = nexttile; hold on

hIce = plot(noZone(CS2.Date),CS2.IceFreeboard_m,'-o', ...
    'Color',blue,'LineWidth',1.5,'MarkerSize',3, ...
    'DisplayName','CS2 ice freeboard');

hSnow = plot(noZone(CS2.Date),CS2.SnowSurfaceFreeboard_m,'--o', ...
    'Color',blue,'LineWidth',1.5,'MarkerSize',3, ...
    'DisplayName','CS2 + SMLG MERRA-2 snow');

% ICESat-2 ATL20 total (snow-surface) freeboard
hIS2 = plot(noZone(IS2.Date),IS2.SmoothedFB_100km_m,'-', ...
    'Color',lightBlue,'LineWidth',1.6, ...
    'DisplayName','IS2 snow surface');

hALS = plot(noZone(ALS.Date),ALS.MeanAll_m,'-s', ...
    'Color',black,'LineWidth',1.8,'MarkerSize',4, ...
    'DisplayName','ALS snow surface');

ylabel('Freeboard (m)')
ylim([0 0.6])

legend([hSnow hIS2 hALS hIce], ...
    'Location','northwest', ...
    'NumColumns',2,'Box','off')

% (e) Multiyear ice fraction
ax(5) = nexttile; hold on
plot(noZone(CS2.Date),CS2.IceType,'-o','Color',blue, ...
    'LineWidth',1.7,'MarkerSize',3.5, ...
    'DisplayName','NSIDC multiyear ice');
ylabel('Multiyear ice fraction')
ylim([0 1])
yticks([0 0.5 1])
legend(ax(5),'Location','northeast','Box','off')

% (f) Ice thickness
ax(6) = nexttile; hold on
plot(noZone(CS2.Date),CS2.IceThickness_m,'-o','Color',blue, ...
    'LineWidth',1.8,'MarkerSize',3.5, ...
    'DisplayName','CS2 regional mean');
plot(dailyDates,imbIceMean,'-','Color',black, ...
    'LineWidth',2,'DisplayName','IMBs');
ylabel('Ice thickness (m)')
set(gca,'YDir','reverse')
ylim([0 3.5])
legend('Location','southwest','Box','off')

% =========================================================
% COMMON FORMATTING
% =========================================================

ticks = datetime(2019,8,1):calmonths(1):datetime(2020,6,1);

for i = 1:6
    a = ax(i);
    a.XLim = [datetime(2019,8,1) datetime(2020,6,1)];
    a.XTick = ticks;
    xtickformat(a,'MMM');
    a.FontName = 'Helvetica';
    a.FontSize = 12;
    a.LineWidth = 0.9;
    a.TickDir = 'out';
    a.Box = 'on';

    if i <= 4
        a.XTickLabel = [];
    end

% ALS observation period
x1 = datetime(2019,10,2);
x2 = datetime(2020,5,10);

yl = ylim(a);

h = patch(a,[x1 x2 x2 x1], ...
    [yl(1) yl(1) yl(2) yl(2)], ...
    [0.65 0.65 0.65], ...
    'FaceAlpha',0.14,'EdgeColor','none', ...
    'HandleVisibility','off');

uistack(h,'bottom');

% xline(a,x1,'-','Color',[0.70 0.70 0.70], ...
%     'LineWidth',0.7,'HandleVisibility','off');
% 
% xline(a,x2,'-','Color',[0.70 0.70 0.70], ...
%     'LineWidth',0.7,'HandleVisibility','off');

    text(a,-0.075,1.06,sprintf('(%c)','a'+i-1), ...
        'Units','normalized','Clipping','off', ...
        'FontName','Helvetica','FontSize',10);

    a.YLabel.FontSize = 13;
end

xlabel(ax(5),'Date')
xlabel(ax(6),'Date')

% =========================================================
% SAVE PNG
% =========================================================

figuresDir = fullfile(projectDir,'figures');

if ~isfolder(figuresDir)
    mkdir(figuresDir);
end

outputPng = fullfile(projectDir,'figures', ...
    'Fig2_forcing.png');

exportgraphics(fig,outputPng,'Resolution',300);
fprintf('Saved: %s\n',outputPng);

% =========================================================
% LOCAL FUNCTION
% =========================================================

function d = noZone(d)
    if ~isempty(d.TimeZone)
        d.TimeZone = '';
    end
    d = d(:);
end