% DIAGNOSTIC: apparent regional ridge formation between ALS surveys and
% its contribution to initial snow depth in 30 m ridge neighborhoods.
%
% Standalone READ-ONLY script. Uses existing A17 predictions and A13 IMB
% processed data; does not rebuild, edit, plot, or write any files.
%
% IMPORTANT: A17 counts directional RIDGE-CREST CROSSINGS along sampled
% transects, not unique ridge objects. Differencing density (crossings/km)
% gives NET apparent new crossings, NOT an observed formation rate.
% Substantial formation and disappearance between surveys are unobservable.
% A loss is distributed proportionally across existing appearance cohorts.
% The resulting formation-time snow-depth offset is a sensitivity scenario.
%
% Predicted accumulation was trained relative to ridge-specific reference
% scans; its conversion to absolute snow depth is approximate.

clc;
clearvars;
P = project_paths();
fReg = fullfile(P.processed,'regional','regional_snow_predictions.mat');
fIMB = fullfile(P.processed,'A13_IMB_snow_ice_processed.mat');
assert(isfile(fReg),'Missing regional A17 output: %s',fReg);
assert(isfile(fIMB),'Missing processed IMB cache: %s',fIMB);

R = load(fReg,'RegionalSnowSummary','Ngrp_sup','Ngrp_bound');
assert(isfield(R,'RegionalSnowSummary') && isfield(R,'Ngrp_sup') && ...
    isfield(R,'Ngrp_bound'),'Unexpected regional A17 cache structure.');
T = R.RegionalSnowSummary;
needed = {'Date','ValidLength_km','SupportedSnow_cm','SupportedFraction', ...
    'BoundedSnow_cm','BoundedFraction'};
assert(all(ismember(needed,T.Properties.VariableNames)), ...
    'Unexpected RegionalSnowSummary columns.');
scan = dateshift(datetime(T.Date(:)),'start','day');
if ~isempty(scan.TimeZone),scan.TimeZone='';end
n = numel(scan);
assert(n>=2 && all(diff(scan)>days(0)),'Scan dates not increasing.');
L = double(T.ValidLength_km(:));
assert(all(isfinite(L)&L>0),'Invalid sampled transect lengths.');

% Reproduce b04_snow_depth.m non-ridged IMB selection; no new processing.
I = load(fIMB,'imbTime','buoySnowCM','labels','snowIncluded');
mt = dateshift(datetime(I.imbTime(:)),'start','day');
if ~isempty(mt.TimeZone),mt.TimeZone='';end
snow = double(I.buoySnowCM);
lab = strtrim(string(I.labels(:)));
inc = logical(I.snowIncluded(:));
assert(isequal(size(snow),[numel(lab),numel(mt)]),'IMB cache size mismatch.');
snow(~inc,:) = NaN;
snow(~isfinite(snow)|snow<0) = NaN;
ridgeIDs = ["DTC11","DTC12","DTC15","DTC22","DTC24","DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
levelIDs = ["DTC08","DTC09","DTC10","DTC20","DTC33","DTC44","T63","T70"];
thickIDs = ["T62","T63","T64","T66","T70","T58","T67","T74","T75","T76"];
thickM = [0.82,1.06,1.74,0.40,0.45,1.57,1.44,1.67,1.65,1.51];
nonridge = inc & ismember(lab,[levelIDs,thickIDs(thickM<2)]) & ...
    ~ismember(lab,[ridgeIDs,deformedIDs]);

% Use scan-end date as upper-bound appearance date for each new cohort.
% 02 Oct pre-existing cohort has no contemporaneous IMB: 10 Oct proxy.
seed = datetime(2019,10,10);
assert(scan(1)<seed,'Unexpected initial scan date.');
cohortDate = [seed;scan(2:end)];
fixedDate = datetime(2019,11,12);
allDates = [cohortDate;fixedDate];
initialDepth = nan(numel(allDates),1);
nb = zeros(numel(allDates),1);
for k=1:numel(allDates)
    sel = mt==allDates(k);
    if ~any(sel),continue;end
    eachBuoy = mean(snow(nonridge,sel),2,'omitnan');
    good = isfinite(eachBuoy);
    nb(k) = nnz(good);
    if nb(k)>=2,initialDepth(k) = mean(eachBuoy(good));end
end
assert(all(isfinite(initialDepth)), ...
    'Non-ridge IMB not available at one or more cohort/12 Nov dates.');

fprintf('\nREGIONAL RIDGE APPEARANCE AND INITIAL SNOW DEPTH\n');
fprintf('30 m crest-centered neighborhoods; A17 regional predictions.\n');
fprintf('First survey %s; pre-existing crossings seeded at %s IMB snow depth.\n', ...
    datestr(scan(1),'dd mmm yyyy'),datestr(seed,'dd mmm yyyy'));
fprintf('Each positive density increment is a NET newly apparent cohort,\n');
fprintf('NOT the true number of ridges formed. Losses removed proportionally.\n');
fprintf('A17 counts ridge CROSSINGS, not distinct ridge objects.\n');
fprintf('Crossing density (per km) is used because sampled length changes.\n');
fprintf('A physical number of newly formed ridges in 5x5 km CANNOT be\n');
fprintf('recovered from these aggregated crossing statistics alone.\n');
fprintf('All values below are read from existing caches; NO refitting.\n');
fprintf('IMB fixed 12 Nov background depth: %.2f cm (N=%d buoys).\n', ...
    initialDepth(end),nb(end));

for mode = 1:2
    if mode==1
        name = 'SUPPORTED W/H (PRIMARY MANUSCRIPT POPULATION)';
        raw = sum(double(R.Ngrp_sup),2);
        acc = double(T.SupportedSnow_cm(:));
        frac = double(T.SupportedFraction(:));
    else
        name = 'ALL BOUNDED QC CROSSINGS (SENSITIVITY)';
        raw = sum(double(R.Ngrp_bound),2);
        acc = double(T.BoundedSnow_cm(:));
        frac = double(T.BoundedFraction(:));
    end
    assert(numel(raw)==n && numel(acc)==n && numel(frac)==n, ...
        'Unexpected survey series length.');
    dens = raw./L;
    assert(all(isfinite(dens)&dens>=0),'Invalid ridge density.');

    % Cohort survival after each survey, proportional removal on density loss.
    live = zeros(n,1);
    cohortByScan = zeros(n,n);
    additions = zeros(n,1);
    losses = zeros(n,1);
    offset = nan(n,1);
    for k=1:n
        if k==1
            live(k) = dens(k);
            additions(k) = dens(k); % pre-existing, NOT new formation!
        else
            delta = dens(k)-dens(k-1);
            if delta>=0
                additions(k) = delta;
                live(k) = delta;
            else
                losses(k) = -delta;
                if dens(k-1)>0
                    live(1:k-1) = live(1:k-1)*dens(k)/dens(k-1);
                end
            end
        end
        cohortByScan(k,:) = live';
        if sum(live)>0
            offset(k) = sum(live.*initialDepth(1:n))/sum(live);
        end
        assert(abs(sum(live)-dens(k))<1e-7*max(1,dens(k)), ...
            'Cohort sum differs from measured crossing density.');
    end

    fprintf('\n%s\n',name);
    fprintf('%-11s %9s %10s %9s %9s %9s %10s %9s\n', ...
        'ALS scan','crossings','sample km','dens/km','net +/km','net -/km','IMB cm','offset cm');
    for k=1:n
        fprintf('%-11s %9.0f %10.1f %9.2f %9.2f %9.2f %10.2f %9.2f\n', ...
            datestr(scan(k),'dd mmm yyyy'),raw(k),L(k),dens(k), ...
            additions(k),losses(k),initialDepth(k),offset(k));
    end
    fprintf('First scan +%.2f/km = EXISTING ridges, not new formation.\n',additions(1));
    fprintf('Subsequent +/km = net new detectable crossings over preceding interval.\n');

    fprintf('\nCONTRIBUTION OF EACH APPEARANCE COHORT TO FINAL MAY OFFSET\n');
    fprintf('%-24s %10s %10s %9s %10s %12s\n', ...
        'Appearance interval','new/km','remain/km','share %%','IMB cm','offset cm');
    for k=1:n
        if k==1
            interval = sprintf('Before %s',datestr(scan(1),'dd mmm'));
        else
            interval = sprintf('%s to %s',datestr(scan(k-1),'dd mmm'), ...
                datestr(scan(k),'dd mmm'));
        end
        weight = cohortByScan(end,k)/dens(end);
        fprintf('%-24s %10.2f %10.2f %9.1f %10.2f %12.2f\n', ...
            interval,additions(k),cohortByScan(end,k),100*weight, ...
            initialDepth(k),weight*initialDepth(k));
    end

    fixedOffset = initialDepth(end);
    fprintf('\nMAY 2020 SUMMARY\n');
    fprintf('  Surviving crossing density: %.2f /km\n',dens(end));
    fprintf('  Predicted A17 accumulation: %.2f cm\n',acc(end));
    fprintf('  Cohort-weighted INITIAL snow: %.2f cm\n',offset(end));
    fprintf('  Approximate ABSOLUTE snow depth = %.2f + %.2f = %.2f cm\n', ...
        acc(end),offset(end),acc(end)+offset(end));
    fprintf('  Fixed Nov background correction: %.2f cm => depth %.2f cm\n', ...
        fixedOffset,acc(end)+fixedOffset);
    fprintf('  Extra effect of cohort weighting alone: %+.2f cm\n', ...
        offset(end)-fixedOffset);
    fprintf('  Estimated fraction of domain (nominal, overlaps uncorrected): %.1f %%\n', ...
        100*frac(end));
    fprintf('  NOTE: %+.2f cm is NOT the total initial-snow correction; that\n', ...
        offset(end)-fixedOffset);
    fprintf('  correction is %.2f cm.\n',offset(end));
end

fprintf('\nINTERPRETATION / LIMITATIONS\n');
fprintf('New detectable crossings are only lower-bound NET increments;\n');
fprintf('there may be additional formation and disappearance within intervals.\n');
fprintf('Changes in ridge width/height, threshold crossing, and survey\n');
fprintf('sampling can also change counts without actual ridge formation.\n');
fprintf('Formation is assumed by the later ALS date in each interval.\n');
fprintf('IMB background snow is a proxy for snow within ridge neighborhoods\n');
fprintf('when they form; this is not measured initial ridge snow depth.\n');
fprintf('A17 predicts accumulation since tracked-ridge reference surveys,\n');
fprintf('not necessarily since cohort formation; sums are exploratory.\n');
fprintf('READ-ONLY. No plots, figures, caches, or files written.\n');
