
% diagnostic_ridge_tracking_duration.m
% Examine observation counts, tracking duration, and snow evolution
% for the 43 tracked MOSAiC ridges.

clear; close all;

root = fileparts(fileparts(mfilename('fullpath')));
file = fullfile(root,'processed','ridge_width_corrected.mat');

assert(isfile(file),'Missing tracked-ridge file: %s',file);
S = load(file,'CorrectedObservations');
T = S.CorrectedObservations;

% Same QC selection as the tracked-ridge analysis
good = logical(T.QCpass) & ...
    isfinite(double(T.H_A35_m)) & ...
    isfinite(double(T.Snow30_cm));
T = T(good,:);

% Observation dates
if ismember('DateNum',T.Properties.VariableNames)
    d = T.DateNum;
elseif ismember('Date',T.Properties.VariableNames)
    d = T.Date;
else
    error('Neither DateNum nor Date exists.');
end

if ~isdatetime(d)
    d = datetime(double(d),'ConvertFrom','datenum');
end
T.ObsDate = dateshift(d,'start','day');
T = T(~isnat(T.ObsDate),:);

% Ridge identifiers: accepts both R1 and numeric 1
T.RidgeNumber = str2double(erase(upper(string(T.RidgeID)),'R'));
assert(all(isfinite(T.RidgeNumber)),'Invalid ridge ID.');
T = sortrows(T,{'RidgeNumber','ObsDate'});

ids = unique(T.RidgeNumber);
n = numel(ids);

assert(n==43,'Expected 43 ridges, found %d.',n);
assert(height(T)==385, ...
    'Expected 385 QC observations, found %d.',height(T));

% Thresholds for illustrative long-term examples
minimumDays = 90;
minimumScans = 5;
initialSnowMax_cm = 5;
laterSnowMin_cm = 20;

Ridge = strings(n,1);
Nscans = zeros(n,1);
Days = zeros(n,1);
FirstDate = NaT(n,1);
LastDate = NaT(n,1);
FirstSnow_cm = nan(n,1);
LastSnow_cm = nan(n,1);
MaxSnow_cm = nan(n,1);
DeltaSnow_cm = nan(n,1);
LowToHigh = false(n,1);

for k = 1:n
    r = T(T.RidgeNumber==ids(k),:);
    snow = double(r.Snow30_cm);

    Ridge(k) = "R" + string(ids(k));
    Nscans(k) = height(r);
    FirstDate(k) = r.ObsDate(1);
    LastDate(k) = r.ObsDate(end);
    Days(k) = days(LastDate(k)-FirstDate(k));

    FirstSnow_cm(k) = snow(1);
    LastSnow_cm(k) = snow(end);
    MaxSnow_cm(k) = max(snow);
    DeltaSnow_cm(k) = snow(end)-snow(1);

    % A later observation must cross the high-snow threshold
    laterHigh = find(snow>=laterSnowMin_cm,1,'first');
    LowToHigh(k) = snow(1)<=initialSnowMax_cm && ...
        ~isempty(laterHigh) && laterHigh>1;
end

D = table(Ridge,Nscans,Days,FirstDate,LastDate, ...
    FirstSnow_cm,LastSnow_cm,MaxSnow_cm, ...
    DeltaSnow_cm,LowToHigh);

fprintf('\n========== TRACKING SUMMARY ==========\n');
fprintf('Ridges: %d\n',n);
fprintf('QC observations: %d\n',height(T));

for m = [3 5 10]
    fprintf('At least %d scans: %d ridges\n', ...
        m,sum(Nscans>=m));
end
for nd = [60 90 120 150]
    fprintf('At least %3d days: %d ridges\n', ...
        nd,sum(Days>=nd));
end

fprintf('Low to high accumulation (<=%.0f to >=%.0f cm): %d\n', ...
    initialSnowMax_cm,laterSnowMin_cm,sum(LowToHigh));

% Rank examples: long coverage, multiple observations,
% and strong accumulation growth
eligible = D.Nscans>=minimumScans & ...
    D.Days>=minimumDays & D.LowToHigh;

fprintf('\n========== BEST LONG-TERM EXAMPLES ==========\n');
examples = D(eligible,:);
examples = sortrows(examples, ...
    {'DeltaSnow_cm','Days'}, {'descend','descend'});
disp(examples);

fprintf('\n========== ALL 43 RIDGES ==========\n');
disp(sortrows(D,{'Days','Nscans'}, ...
    {'descend','descend'}));

% Plot the five strongest qualifying examples
nPlot = min(5,height(examples));

if nPlot>0
    figure('Color','w');
    hold on;

    colors = lines(nPlot);

    for k = 1:nPlot
        id = str2double(erase(examples.Ridge(k),'R'));
        r = T(T.RidgeNumber==id,:);

        plot(r.ObsDate,r.Snow30_cm,'-o', ...
            'Color',colors(k,:), ...
            'MarkerSize',4,'LineWidth',1.3, ...
            'DisplayName',char(examples.Ridge(k)));
    end

    xlabel('Date');
    ylabel('Snow accumulation within 30 m (cm)');
    legend('Location','best','NumColumns',2);
    xtickformat('MMM');
    box on;
    hold off;
end
