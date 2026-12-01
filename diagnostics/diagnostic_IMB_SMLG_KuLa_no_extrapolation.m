% DIAGNOSTIC: IMB / SnowModel-LG / KuLa / tracked crest lowering
% Based on existing b03/b04 (IMB), a08 (crest freeboard), a10 (Fig. 4 population).
clear;
root = fileparts(fileparts(mfilename('fullpath')));
proc = fullfile(root,'processed');

fprintf('\n========================================================\n');
fprintf('1. NON-RIDGE IMB ACCUMULATION: 10 OCT 2019 - 10 MAY 2020\n');
fprintf('========================================================\n');

% Uses the exact individual-buoy cache made by b03_imb_processing.m.
imbFile = fullfile(proc,'A13_IMB_snow_ice_processed.mat');
assert(isfile(imbFile),['Missing %s\nRun the existing b03_imb_processing.m first.'],imbFile);
B = load(imbFile,'imbTime','buoySnowCM','labels','snowIncluded');
time = B.imbTime(:);
if isempty(time.TimeZone),time.TimeZone='UTC';end
labels = string(B.labels(:));
included = logical(B.snowIncluded(:));
snow = double(B.buoySnowCM);
assert(isequal(size(snow),[numel(labels),numel(time)]),'IMB matrix size mismatch.');
snow(~included,:) = NaN;
snow(~isfinite(snow) | snow<0) = NaN;

% EXACT non-ridge classification and 5-day paired increment settings from b04.
ridgeIDs = ["DTC11","DTC12","DTC15","DTC22","DTC24", ...
            "DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
verifiedLevelIDs = ["DTC08","DTC09","DTC10","DTC20", ...
                    "DTC33","DTC44","T63","T70"];
thicknessIDs = ["T62","T63","T64","T66","T70","T58", ...
                "T67","T74","T75","T76"];
thicknessM = [0.82,1.06,1.74,0.40,0.45,1.57,1.44,1.67,1.65,1.51];
nonridge = included & ismember(labels, ...
    [verifiedLevelIDs,thicknessIDs(thicknessM<2)]) & ...
    ~ismember(labels,[ridgeIDs,deformedIDs]);

ref = datetime(2019,10,10,'TimeZone','UTC');
endALS = datetime(2020,5,10,'TimeZone','UTC');
april = datetime(2020,4,15,'TimeZone','UTC');
dates = (ref:days(1):endALS)';
daily = NaN(numel(labels),numel(dates));
day = dateshift(time,'start','day');
for k=1:numel(dates)
    ix = day==dates(k);
    if any(ix),daily(:,k)=mean(snow(:,ix),2,'omitnan');end
end
knots = (ref:days(5):endALS)';
if knots(end)~=endALS,knots(end+1)=endALS;end
[found,idx] = ismember(knots,dates);
assert(all(found),'IMB knot dates missing.');
chain = NaN(numel(knots),1);chain(1)=0;
nPairs = zeros(numel(knots)-1,1);
for j=1:numel(nPairs)
    good = nonridge & isfinite(daily(:,idx(j))) & ...
        isfinite(daily(:,idx(j+1)));
    nPairs(j)=nnz(good);
    if nPairs(j)>=5 && isfinite(chain(j))
        delta = daily(good,idx(j+1))-daily(good,idx(j));
        chain(j+1)=chain(j)+mean(delta);
    end
end
fprintf('Non-ridge instruments selected: %d\n',nnz(nonridge));
fprintf('Five-day steps with >=5 paired buoys: %d/%d\n', ...
    nnz(nPairs>=5),numel(nPairs));
for d=[april;endALS]'
    % Interpolate UNSMOOTHED 5-day chain only between valid bounding knots.
    value=interp1(datenum(knots),chain,datenum(d),'linear',NaN);
    if ~isfinite(value)
        fprintf('10 Oct to %s: unavailable (missing paired-buoy support)\n', ...
            datestr(d,'dd-mmm-yyyy'));
    else
        tag='knot';
        if ~any(knots==d),tag='linearly interpolated from 5-day knots';end
        fprintf('10 Oct to %s: %+6.2f cm (%s, unsmoothed)\n', ...
            datestr(d,'dd-mmm-yyyy'),value,tag);
    end
end
if isfinite(chain(end))
    fprintf('DISCUSSION: observed non-ridge accumulation to ALS end = %.2f cm\n',chain(end));
end

% =========================================================
% SAME-PERIOD SNOWMODEL-LG / KuLa COMPARISON FROM FIGURE 1
% =========================================================
% These are the EXACT values of the already prepared Figure 1 curves.
% b04_snow_depth.m stores Gaussian display-smoothed SMLG (sigma = 4 d)
% and KuLa (sigma = 5 d). Do not mistake this diagnostic for a fresh
% reprocessing of the raw model or KuLa input NetCDF data.
% KuLa values after the last supported date are NEVER used.
% Monthly product anchors are reported without any new extrapolation.
figureSnowFile=fullfile(proc,'A53_snow_depth_for_environmental_figure.mat');
assert(isfile(figureSnowFile), ...
    ['Missing Figure 1 snow cache: %s\n' ...
     'Run existing b04_snow_depth.m in its normal workflow first.'], ...
     figureSnowFile);
F=load(figureSnowFile,'SnowFig');
assert(isfield(F,'SnowFig'),'Missing SnowFig in %s',figureSnowFile);
G=F.SnowFig;
required={'modelDates','studyDates','merraCm','eraCm', ...
          'kulaCm','kulaEstimated'};
assert(all(isfield(G,required)), ...
    'Figure 1 snow cache is missing expected fields.');
modelTime=G.modelDates(:);studyTime=G.studyDates(:);
if isempty(modelTime.TimeZone),modelTime.TimeZone='UTC';end
if isempty(studyTime.TimeZone),studyTime.TimeZone='UTC';end
refIdxModel=find(modelTime==ref,1);
assert(~isempty(refIdxModel), ...
    '10 Oct model reference missing from the Figure 1 cache.');
merra=double(G.merraCm(:));era=double(G.eraCm(:));
kula=double(G.kulaCm(:));kulaHeld=logical(G.kulaEstimated(:));
assert(numel(merra)==numel(modelTime) && ...
       numel(era)==numel(modelTime) && ...
       numel(kula)==numel(studyTime) && ...
       numel(kulaHeld)==numel(studyTime), ...
       'Figure 1 snow cache lengths do not agree.');

fprintf('\n========================================================\n');
fprintf('2. SNOWMODEL-LG SAME-DATE COMPARISON / KuLa SUPPORTED PERIOD\n');
fprintf('========================================================\n');
fprintf('Figure 1 cache: A53_snow_depth_for_environmental_figure.mat\n');
fprintf('Reference: 10-Oct-2019 (change from absolute snow depth)\n');
fprintf('SnowModel-LG: MERRA-2 and ERA5; Figure 1 plotted curves.\n');
fprintf('KuLa: seasonal climatology, not a MOSAiC-year measurement.\n');
fprintf('All changes below are snow-depth differences in cm.\n\n');
fprintf('%-12s %12s %12s %s\n', ...
    'End date','MERRA-2','ERA5','KuLa');
for d=[april;endALS]'
    iM=find(modelTime==d,1);
    assert(~isempty(iM), ...
        'Figure 1 cache missing model date %s.',datestr(d));
    deltaM=merra(iM)-merra(refIdxModel);
    deltaE=era(iM)-era(refIdxModel);
    fprintf('%-12s %+12.3f %+12.3f %s\n', ...
        datestr(d,'dd-mmm-yyyy'),deltaM,deltaE, ...
        'KuLa reported separately below');
end

% KuLa: first and last SUPPORTED values only. No extrapolation,
% constant-tail values, regression, or inferred May observations.
% The existing A53 cache contains daily values calculated by b04
% from spatially averaged monthly KuLa climatology. The Oct-15 and
% Apr-15 dates are the monthly time anchors; selecting these
% endpoints does not perform any additional temporal interpolation.
validKuLa=isfinite(kula) & ~kulaHeld;
assert(any(validKuLa),'No supported KuLa values in Figure 1 cache.');
firstK=find(validKuLa,1,'first');
lastK=find(validKuLa,1,'last');
assert(firstK<lastK,'Too few supported KuLa values.');
fprintf('\nKuLa (SUPPORTED endpoints only; no May extension)\n');
fprintf('First supported date: %s | depth: %.3f cm\n', ...
    datestr(studyTime(firstK),'dd-mmm-yyyy'),kula(firstK));
fprintf('Last supported date:  %s | depth: %.3f cm\n', ...
    datestr(studyTime(lastK),'dd-mmm-yyyy'),kula(lastK));
fprintf('First-to-last supported change: %+.3f cm\n', ...
    kula(lastK)-kula(firstK));

% Optional: strictly compare the two monthly product anchor dates.
% There is no interpolation between dates in this subtraction.
kuOct=datetime(2019,10,15,'TimeZone','UTC');
kuApr=datetime(2020,4,15,'TimeZone','UTC');
iOct=find(studyTime==kuOct & validKuLa,1);
iApr=find(studyTime==kuApr & validKuLa,1);
if ~isempty(iOct) && ~isempty(iApr)
    fprintf('Monthly-anchor dates (15 Oct to 15 Apr): %.3f -> %.3f cm\n', ...
        kula(iOct),kula(iApr));
    fprintf('Monthly-anchor difference: %+.3f cm\n', ...
        kula(iApr)-kula(iOct));
else
    fprintf('Monthly-anchor comparison unavailable in cache.\n');
end
fprintf(['NOTE: These KuLa numbers use the existing A53 Figure 1 ' ...
    'display-smoothed curve,\n']);
fprintf(['      originally constructed from monthly climatology by b04. ' ...
    'No additional temporal\n']);
fprintf(['      interpolation or extrapolation is performed here. ' ...
    'They are NOT raw monthly NetCDF values.\n']);
fprintf(['      There is NO supported KuLa estimate for 10 May 2020.\n']);

fprintf('\n========================================================\n');
fprintf('3. TRACKED RIDGE CREST LOWERING: FIRST TO LAST QC SCAN\n');
fprintf('========================================================\n');

f08=fullfile(proc,'tracked_ridge_observations.mat');
f10=fullfile(proc,'ridge_width_corrected.mat');
assert(isfile(f08),'Missing a08 output: %s',f08);
assert(isfile(f10),'Missing a10 output: %s',f10);
A=load(f08,'TrackedObservations');
C=load(f10,'CorrectedObservations');
T=A.TrackedObservations;W=C.CorrectedObservations;
needT={'RidgeID','ScanIndex','DateNum','QCpass','CrestFreeboard_m', ...
       'ModalFreeboard_m'};
needW={'RidgeID','ScanIndex','QCpass','W_min_m','WH_min', ...
       'Snow30_cm'};
assert(all(ismember(needT,T.Properties.VariableNames)),'a08 table fields missing.');
assert(all(ismember(needW,W.Properties.VariableNames)),'a10 table fields missing.');
% Match the Fig. 4 population (a10 QC), not all A08 raw observations.
validW=logical(W.QCpass) & isfinite(W.W_min_m) & W.W_min_m>0 & ...
    isfinite(W.WH_min) & W.WH_min>0 & isfinite(W.Snow30_cm);
W=W(validW,:);
keysT=[double(T.RidgeID),double(T.ScanIndex)];
keysW=[double(W.RidgeID),double(W.ScanIndex)];
[hit,loc]=ismember(keysW,keysT,'rows');
assert(all(hit),'One or more a10 ridge-scans missing from a08.');
T=T(loc,:);
valid=logical(T.QCpass) & isfinite(T.CrestFreeboard_m) & ...
    isfinite(T.ModalFreeboard_m) & isfinite(T.DateNum);
T=T(valid,:);
ids=unique(T.RidgeID);
rows=[];
for k=1:numel(ids)
    q=find(T.RidgeID==ids(k));
    [~,order]=sort(T.DateNum(q));q=q(order);
    if numel(q)<2,continue;end
    a=q(1);b=q(end);
    dAbs=100*(T.CrestFreeboard_m(b)-T.CrestFreeboard_m(a));
    dRel=100*((T.CrestFreeboard_m(b)-T.ModalFreeboard_m(b)) ...
       -(T.CrestFreeboard_m(a)-T.ModalFreeboard_m(a)));
    dt=T.DateNum(b)-T.DateNum(a);
    rows(end+1,:)=[double(ids(k)),numel(q),dt,dAbs,dRel]; %#ok<SAGROW>
end
assert(~isempty(rows),'No ridges with two valid crest observations.');
fprintf('Matched A10 observations with valid crest: %d\n',height(T));
fprintf('Ridges with >=2 usable dates: %d\n',size(rows,1));
for typ=1:2
    if typ==1,delta=rows(:,4);label='ABSOLUTE snow-surface crest freeboard';
    else,delta=rows(:,5);label='Crest elevation ABOVE modal freeboard';end
    fprintf('\n%s\n',label);
    fprintf('Lowered: %d/%d (%.1f%%) | raised: %d | unchanged: %d\n', ...
        nnz(delta<0),numel(delta),100*mean(delta<0), ...
        nnz(delta>0),nnz(delta==0));
    fprintf('Mean change: %+6.2f cm; median: %+6.2f cm\n', ...
        mean(delta),median(delta));
end
fprintf('\nIndividual ridges (negative change = lowering):\n');
fprintf(' Ridge  Nobs  Days   dCrest(cm)  dCrest-minus-modal(cm)\n');
for k=1:size(rows,1)
    fprintf(' R%-4d %4d  %5.0f   %+9.2f       %+9.2f\n', ...
        round(rows(k,1)),round(rows(k,2)),rows(k,3),rows(k,4),rows(k,5));
end
fprintf('\nNOTE: Crest lowering alone does not prove ice sinking.\n');
fprintf('Nothing has been saved.\n');
