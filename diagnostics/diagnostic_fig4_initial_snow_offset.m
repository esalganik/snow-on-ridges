%% Independent diagnostic: initial snow depth and Figure 4 30 m biases
% READ ONLY. Does NOT call or modify any existing processing/plot scripts.
% Put in the repository scripts/ directory and run.
% IMB: same explicit non-ridge site selection as b04_snow_depth.m.
% SMP: same six core snow sites and 21-day Gaussian support as b04.
% Reference: 12 Nov 2019 (R1 reference ALS). Units throughout: cm.
% Figure 4 biases and RMSE below are the outputs of the previous standalone
% +/-15 m matched-position diagnostic (not recalculated here).

scriptDir = fileparts(mfilename('fullpath'));
root = fileparts(scriptDir);
refDate = datetime(2019,11,12);
mpDate = datetime([2020 1 8;2020 1 19;2020 2 21]);
alsDate = datetime([2020 1 16;2020 1 21;2020 2 17]);
biasCm = [-2.5;-11.3;-19.7];
rmseCm = [16.0;20.4;26.8];

fprintf('\nFIGURE 4: INITIAL SNOW DEPTH SENSITIVITY (30 m window)\n');
fprintf('R1 reference ALS: %s; bias = ALS accumulation - MP snow depth\n',datestr(refDate));
fprintf('Corrected ALS snow depth = ALS accumulation + reference-date background snow depth.\n');
fprintf('The offset is an assumption, NOT a direct ridge snow-depth measurement.\n\n');

%% 1) Non-ridge IMB: daily site-balanced mean from actual buoy observations
imbCache = fullfile(root,'processed','A13_IMB_snow_ice_processed.mat');
imbNetCDF = fullfile(root,'data','MOSAiC_IMB_extended_v1.nc');
if isfile(imbCache)
    B = load(imbCache,'imbTime','buoySnowCM','labels','snowIncluded');
    time = B.imbTime(:);
    snowCm = double(B.buoySnowCM);
    labels = strtrim(string(B.labels(:)));
    included = logical(B.snowIncluded(:));
    source = 'processed A13 IMB cache';
elseif isfile(imbNetCDF)
    error(['Missing processed IMB cache: %s\n' ...
        'Run the existing IMB processing separately if needed; this diagnostic does not build caches.'],imbCache);
else
    error('Missing IMB input: %s',imbCache);
end
assert(size(snowCm,1)==numel(labels) && size(snowCm,2)==numel(time), ...
    'Unexpected IMB cache array dimensions.');
if ~isempty(time.TimeZone),time.TimeZone='';end
snowCm(~included,:) = NaN;
snowCm(~isfinite(snowCm) | snowCm<0)=NaN;

% Exact groups used by b04_snow_depth.m (no automatic ice-type guesses).
ridgeIDs = ["DTC11","DTC12","DTC15","DTC22","DTC24", ...
            "DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
verifiedLevelIDs = ["DTC08","DTC09","DTC10","DTC20", ...
                    "DTC33","DTC44","T63","T70"];
thicknessIDs = ["T62","T63","T64","T66","T70","T58","T67", ...
                "T74","T75","T76"];
thicknessM = [0.82,1.06,1.74,0.40,0.45,1.57,1.44, ...
              1.67,1.65,1.51];
presumedNonridgeIDs = thicknessIDs(thicknessM<2);
primary = included & ismember(labels,[verifiedLevelIDs,presumedNonridgeIDs]) & ...
          ~ismember(labels,[ridgeIDs,deformedIDs]);
use = dateshift(time,'start','day')==refDate;
assert(any(use),'IMB cache has no measurements on reference date.');
siteMeans = mean(snowCm(primary,use),2,'omitnan');
validIMB = isfinite(siteMeans);
imbN = nnz(validIMB);
if imbN>0
    imbOffset = mean(siteMeans(validIMB));
    fprintf('IMB: %s; reference-date non-ridge snow = %.2f cm (N=%d buoys).\n', ...
        source,imbOffset,imbN);
else
    imbOffset = NaN;
    fprintf('IMB: no usable non-ridge buoys on 12 November.\n');
end

%% 2) SMP: optional, independent source; reconstruct LOCAL time estimate
smpFile = fullfile(root,'data','SnowMicroPen_MOSAiC.tab');
smpOffset=NaN; smpN=0;
if isfile(smpFile)
    fid=fopen(smpFile,'rt');
    assert(fid>=0,'Cannot open %s',smpFile);
    headerLine=NaN; count=0;
    while true
        s=fgetl(fid);
        if ~ischar(s),break;end
        count=count+1;
        if startsWith(s,sprintf('Event\tDate/Time\t'))
            headerLine=count;break
        end
    end
    fclose(fid);
    assert(isfinite(headerLine),'SMP table header not found.');
    T=readtable(smpFile,'FileType','text','Delimiter','\t', ...
        'NumHeaderLines',headerLine-1,'VariableNamingRule','preserve');
    required={'Event','Date/Time','Location','Snow h [m]'};
    assert(all(ismember(required,T.Properties.VariableNames)),'Unexpected SMP columns.');
    ev=strtrim(string(T.('Event')));
    loc=strtrim(string(T.('Location')));
    tm=datetime(string(T.('Date/Time')),'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
    hs=100*double(T.('Snow h [m]'));
    ok=~isnat(tm) & isfinite(hs) & hs>=0 & ...
       tm>=datetime(2019,10,1) & tm<datetime(2020,5,11);
    ev=ev(ok);loc=loc(ok);tm=tm(ok);hs=hs(ok);
    coreSites=["snow1-A1","snow1-A3","snow1-A5", ...
               "snow2-A2","snow2-A8","snow3-A6"];
    ok=ismember(lower(loc),lower(coreSites));
    R=table(ev(ok),loc(ok),dateshift(tm(ok),'start','day'),hs(ok), ...
        'VariableNames',{'Event','Location','Date','Depth'});
    % Equal event weight within each site/day (as in b04_snow_depth.m).
    [g1,e1,l1,d1]=findgroups(R.Event,R.Location,R.Date);
    val1=splitapply(@mean,R.Depth,g1);
    E=table(e1,l1,d1,val1,'VariableNames',{'Event','Location','Date','Depth'});
    [g2,l2,d2]=findgroups(E.Location,E.Date);
    val2=splitapply(@mean,E.Depth,g2);
    SD=table(l2,d2,val2,'VariableNames',{'Location','Date','Depth'});
    estimates=NaN(numel(coreSites),1);
    nearest=NaN(numel(coreSites),1);
    for k=1:numel(coreSites)
        useSite=strcmpi(SD.Location,coreSites(k));
        d=SD.Date(useSite); h=SD.Depth(useSite);
        if numel(d)<5 || days(max(d)-min(d))<45,continue;end
        lag=abs(days(d-refDate));
        nearest(k)=min(lag);
        useLocal=lag<=21;
        if ~any(useLocal),continue;end
        w=exp(-0.5*(lag(useLocal)/21).^2);
        estimates(k)=sum(w.*h(useLocal))/sum(w);
    end
    smpN=nnz(isfinite(estimates));
    if smpN>0
        smpOffset=mean(estimates,'omitnan');
        fprintf('SMP: reference-date supported estimate = %.2f cm (N=%d core sites, Gaussian 21 d).\n', ...
            smpOffset,smpN);
        fprintf('SMP: nearest actual site observation: %.0f to %.0f days from reference.\n', ...
            min(nearest(isfinite(estimates))),max(nearest(isfinite(estimates))));
    else
        fprintf('SMP: no core sites have supported estimates at reference date.\n');
    end
else
    fprintf('SMP: optional file absent; skipped (%s).\n',smpFile);
end

%% 3) Compare observed, corrected biases and derived RMSE, no model refitting
fprintf('\n%-12s %-12s %9s %9s %9s\n', ...
    'MP date','ALS date','Bias cm','RMSE cm','Offset cm');
for k=1:numel(biasCm)
    fprintf('%-12s %-12s %+9.1f %9.1f %9.1f\n', ...
        datestr(mpDate(k),'dd mmm yyyy'),datestr(alsDate(k),'dd mmm yyyy'), ...
        biasCm(k),rmseCm(k),0);
end
names={'IMB','SMP'}; offsets=[imbOffset,smpOffset];
for j=1:2
    h0=offsets(j);
    if ~isfinite(h0),continue;end
    fprintf('\n%s offset: %.2f cm\n',names{j},h0);
    fprintf('%-12s %12s %12s\n','MP date','New bias cm','New RMSE cm');
    for k=1:numel(biasCm)
        % For uniform additive correction, mean squared residual changes exactly:
        % newMSE = oldMSE + 2*offset*oldBias + offset^2.
        newBias=biasCm(k)+h0;
        newRMSE=sqrt(max(0,rmseCm(k)^2+2*h0*biasCm(k)+h0^2));
        fprintf('%-12s %+12.2f %12.2f\n',datestr(mpDate(k),'dd mmm yyyy'), ...
            newBias,newRMSE);
    end
end
fprintf('\nCAUTION: Table uses previously rounded Figure 4 bias/RMSE outputs.\n');
fprintf('Offsets assume ridge-window initial depth equals non-ridge depth.\n');
fprintf('No figures, caches or output files were written.\n');
