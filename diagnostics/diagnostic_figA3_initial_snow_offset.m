% INDEPENDENT FIGURE A3 DIAGNOSTIC -- no existing scripts run or modified.
% Read-only: recomputes Allie's Ridge +/-15 m profiles with the exact
% d03_plot_allies_validation registration, 7 Jan 2020 ALS reference,
% hydrostatic correction, and eight displayed visits (two excluded A2
% visits intentionally remain excluded, as in Figure A3).
% Reports paired-position biases/RMSE (correctable via additive offset)
% AND original Figure A3 footprint-mean biases (different statistic).
% Results are printed only; no figures, caches, or files are written.

scriptDir=fileparts(mfilename('fullpath'));
root=fileparts(scriptDir);
refDate=datetime(2020,1,7);
fprintf('\nFIGURE A3: ALLIE''S RIDGE INITIAL SNOW DEPTH SENSITIVITY\n');
fprintf('Reference ALS: 07 Jan 2020; window +/-15 m; bias = ALS - MP\n');
fprintf('Non-ridge offsets are ASSUMED ridge-window initial snow depths.\n\n');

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
    fprintf('IMB: no usable non-ridge buoys on 7 January.\n');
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


%% Recompute original Figure A3 30 m validation profiles (no plotting)
work_dir=fullfile(root,'processed','allies_validation');
als_file=fullfile(work_dir,'MP01_final_colocation.mat');
mp_file=fullfile(work_dir,'allies_magnaprobe_prepared.mat');
mode_file=fullfile(root,'processed','ALS_whole_scan_modal_freeboard.mat');
assert(isfile(als_file)&&isfile(mp_file), ...
    'Missing prepared Allie''s Ridge ALS/MP MAT inputs.');
if ~isfile(mode_file)
    listing=dir(fullfile(root,'processed','*modal*.mat'));
    candidates={};
    for i=1:numel(listing)
        p=fullfile(listing(i).folder,listing(i).name);
        v=whos('-file',p);
        if all(ismember({'modal_freeboard','scan_times'},{v.name}))
            candidates{end+1}=p; %#ok<AGROW>
        end
    end
    assert(numel(candidates)==1,'Cannot uniquely identify modal freeboard MAT file');
    mode_file=candidates{1};
end
D=load(mp_file,'ref','icecs_anchor_xy','als_anchor_xy','rotation_deg','S_adjusted');
S=D.S_adjusted;
G=load(als_file,'x_ridge','y_ridge','scan_times','use_for_analysis');
MO=load(mode_file,'modal_freeboard','scan_times');
A=matfile(als_file);
xg=double(G.x_ridge(:)');yg=double(G.y_ridge(:));
times=G.scan_times(:);qc=logical(G.use_for_analysis(:));
i0=find(dateshift(times,'start','day')==refDate,1);
assert(~isempty(i0)&&qc(i0),'Missing QC 7 Jan reference ALS survey');
Zref=double(A.Zridge_aligned(:,:,i0));
ids={'A1','A2','A3'};
mp_dates=[datetime(2020,1,17),datetime(2020,1,31), ...
          datetime(2020,2,12),datetime(2020,2,28),datetime(2020,4,10)];
mp_along_offsets_m=[-12 -11 NaN -11 -12; ...
                     NaN NaN -10 -11 0; ...
                     NaN NaN -11 -11 -11];
cross_grid=(-45:0.5:45)';
profile_grid=(-30:0.5:30)';
results=struct('name',{},'mpDate',{},'alsDate',{},'x',{},'mp',{}, ...
    'als',{},'footprintBias',{},'pairedBias',{},'rmse',{},'n',{});
for k=1:numel(mp_dates)
    mdate=mp_dates(k);
    for j=1:numel(ids)
        if strcmp(ids{j},'A2') && (mdate==datetime(2020,2,28) || ...
            mdate==datetime(2020,4,10))
            continue; % exactly the eight displayed Figure A3 comparisons
        end
        si=find(strcmp({S.id},ids{j}) & [S.date]==mdate,1);
        if isempty(si),continue;end
        assert(isfinite(mp_along_offsets_m(j,k)),'Missing original MP offset');
        lag=days(times-mdate);
        eligible=find(lag>=-14 & lag<=15 & times>refDate);
        eq=eligible(qc(eligible));
        assert(~isempty(eq),'No eligible QC ALS for MP %s',datestr(mdate));
        preferred=eq(lag(eq)>=0 & lag(eq)<=7);
        if ~isempty(preferred)
            [~,ind]=min(lag(preferred));ix=preferred(ind);
        else
            [~,ind]=min(abs(lag(eq)));ix=eq(ind);
        end
        now_date=dateshift(times(ix),'start','day');
        im=find(dateshift(MO.scan_times(:),'start','day')==now_date,1);
        assert(~isempty(im),'Missing modal freeboard for %s',datestr(now_date));
        threshold=double(MO.modal_freeboard(im))+0.45;
        sy=year(times(ix));if month(times(ix))<8,sy=sy-1;end
        rho_s=239.78+0.35*days(times(ix)-datetime(sy,8,1));
        factor=1024/(1024-rho_s);
        Znow=double(A.Zridge_aligned(:,:,ix));
        pa=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            10,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        P=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            2,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        assert(isfinite(pa.crest_x)&&P.nsections>0,'Invalid profile for %s',ids{j});
        xmp=double(S(si).x_fixed(:))-D.icecs_anchor_xy(1) ...
            -pa.crest_x+mp_along_offsets_m(j,k);
        hmp=double(S(si).snow(:));
        ok=isfinite(xmp)&isfinite(hmp);xmp=xmp(ok);hmp=hmp(ok);
        [xmp,ii]=sort(xmp);hmp=hmp(ii);
        pred=interp1(P.x,P.snow,xmp,'linear',NaN);
        ok=isfinite(xmp)&isfinite(hmp)&isfinite(pred)&abs(xmp)<=15;
        assert(nnz(ok)>=3,'Too few matched samples in %s %s',ids{j},datestr(mdate));
        d=pred(ok)-hmp(ok);
        fp=footprint_mean_bias_local(xmp,hmp,P.x,P.snow,[-15 15]);
        results(end+1)=struct('name',string(ids{j}),'mpDate',mdate, ...
            'alsDate',now_date,'x',xmp(ok),'mp',hmp(ok), ...
            'als',pred(ok),'footprintBias',fp,'pairedBias',mean(d), ...
            'rmse',sqrt(mean(d.^2)),'n',nnz(ok)); %#ok<SAGROW>
    end
end
assert(numel(results)==8,'Expected eight Figure A3 comparisons; found %d',numel(results));

%% Report uncorrected and externally offset corrected matched-sample metrics
fprintf('\nOriginal Figure A3, 30 m window (cm):\n');
fprintf('%-3s %-11s %-11s %5s %11s %11s %10s\n', ...
    'ID','MP date','ALS date','N','Fig bias','Pair bias','RMSE');
for i=1:numel(results)
    V=results(i);
    fprintf('%-3s %-11s %-11s %5d %+11.2f %+11.2f %10.2f\n', ...
        char(V.name),datestr(V.mpDate,'dd mmm yyyy'), ...
        datestr(V.alsDate,'dd mmm yyyy'),V.n,100*V.footprintBias, ...
        100*V.pairedBias,100*V.rmse);
end
fprintf('Fig bias = mean ALS profile within window - mean MP within window.\n');
fprintf('Pair bias/RMSE = differences at matched MP positions.\n');

names={'IMB','SMP'}; offsets=[imbOffset,smpOffset];
for s=1:2
    if ~isfinite(offsets(s)),continue;end
    delta=offsets(s)/100; % cm -> m
    fprintf('\n%s correction: +%.2f cm at 07 Jan 2020\n',names{s},offsets(s));
    fprintf('%-3s %-11s %12s %12s %13s\n', ...
        'ID','MP date','Fig bias cm','Pair bias cm','RMSE cm');
    for i=1:numel(results)
        V=results(i);
        d=V.als+delta-V.mp;
        fprintf('%-3s %-11s %+12.2f %+12.2f %13.2f\n', ...
            char(V.name),datestr(V.mpDate,'dd mmm yyyy'), ...
            100*V.footprintBias+offsets(s),100*mean(d),100*sqrt(mean(d.^2)));
    end
end
allOriginal=[];
for i=1:numel(results)
    allOriginal=[allOriginal;results(i).als(:)-results(i).mp(:)]; %#ok<AGROW>
end
fprintf('\nPooled matched positions across eight displayed comparisons: N=%d\n',numel(allOriginal));
fprintf('Original: bias %+.2f cm, RMSE %.2f cm\n', ...
    100*mean(allOriginal),100*sqrt(mean(allOriginal.^2)));
for s=1:2
    if ~isfinite(offsets(s)),continue;end
    d=allOriginal+offsets(s)/100;
    fprintf('%s corrected: bias %+.2f cm, RMSE %.2f cm\n', ...
        names{s},100*mean(d),100*sqrt(mean(d.^2)));
end
fprintf('\nPooled N is measurement positions, NOT independent ridges.\n');
fprintf('Offsets are non-ridge proxies, NOT measured initial ridge snow depth.\n');
fprintf('No figures, caches, or files were written.\n');

function bias=footprint_mean_bias_local(xmp,hmp,xals,hals,bounds)
% Exact Figure A3 footprint-mean-bias definition.
bias=NaN;
inmp=xmp>=bounds(1)&xmp<=bounds(2)&isfinite(hmp);
inals=xals>=bounds(1)&xals<=bounds(2)&isfinite(hals);
if nnz(inmp)>=3 && nnz(inals)>=3
    bias=mean(hals(inals))-mean(hmp(inmp));
end
end

function P=compute_one(id,D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
    halfwidth,step,shift_xy,search_region,sigma,maxjump,penalty, ...
    peak_search,min_fraction,factor,threshold)
P=struct('x',profile_grid,'snow',nan(size(profile_grid)), ...
    'fbnow',nan(size(profile_grid)),'sail_bounds',[NaN NaN], ...
    'crest_x',NaN,'nsections',0);
ir=find(strcmp({D.ref.id},id),1);
assert(~isempty(ir),'Missing transect %s',id);
icecs_x=cross_grid+D.icecs_anchor_xy(1);
icecs_y=interp1(D.ref(ir).x(:),D.ref(ir).y(:),icecs_x,'linear',NaN);
R=[cosd(D.rotation_deg) -sind(D.rotation_deg); ...
   sind(D.rotation_deg) cosd(D.rotation_deg)];
xy=R*([icecs_x';icecs_y']-D.icecs_anchor_xy(:));
xc=xy(1,:)'+D.als_anchor_xy(1)+shift_xy(1);
yc=xy(2,:)'+D.als_anchor_xy(2)+shift_xy(2);
tx=gradient(xc);ty=gradient(yc);tn=hypot(tx,ty);
nx=-ty./tn;ny=tx./tn;
nx(~isfinite(nx))=0;ny(~isfinite(ny))=0;
off=(-halfwidth:step:halfwidth);
ns=numel(off);np=numel(profile_grid);
W0=nan(numel(cross_grid),ns);W1=W0;
for b=1:ns
    xx=xc+off(b)*nx; yy=yc+off(b)*ny;
    W0(:,b)=interp2(xg,yg,Zref,xx,yy,'linear',NaN);
    W1(:,b)=interp2(xg,yg,Znow,xx,yy,'linear',NaN);
end
idx=find(cross_grid>=search_region(1)&cross_grid<=search_region(2));
ic0=track_continuous_crest(W0(idx,:),cross_grid(idx),sigma,maxjump,penalty);
ic1=track_continuous_crest(W1(idx,:),cross_grid(idx),sigma,maxjump,penalty);
p0=nan(np,ns);p1=p0;cx0=nan(1,ns);cx1=cx0;
for b=1:ns
    [p0(:,b),cx0(b)]=center_one(W0(:,b),ic0(b),idx,cross_grid,profile_grid,peak_search);
    [p1(:,b),cx1(b)]=center_one(W1(:,b),ic1(b),idx,cross_grid,profile_grid,peak_search);
end
valid=isfinite(cx0)&isfinite(cx1);
P.nsections=nnz(valid);
if P.nsections<max(1,ceil(ns*min_fraction)),return;end
f0=mean(p0(:,valid),2,'omitnan');
P.fbnow=mean(p1(:,valid),2,'omitnan');
P.snow=max(P.fbnow-f0,0)*factor;
P.crest_x=median(cx0(valid),'omitnan');
above=isfinite(P.fbnow)&P.fbnow>=threshold;
[~,i0]=min(abs(profile_grid));
if ~above(i0),return;end
il=i0;ir=i0;
while il>1 && above(il-1),il=il-1;end
while ir<np && above(ir+1),ir=ir+1;end
left=profile_grid(il);right=profile_grid(ir);
if il>1 && isfinite(P.fbnow(il-1)) && P.fbnow(il)~=P.fbnow(il-1)
    left=profile_grid(il-1)+(threshold-P.fbnow(il-1))* ...
        (profile_grid(il)-profile_grid(il-1))/(P.fbnow(il)-P.fbnow(il-1));
end
if ir<np && isfinite(P.fbnow(ir+1)) && P.fbnow(ir+1)~=P.fbnow(ir)
    right=profile_grid(ir)+(threshold-P.fbnow(ir))* ...
        (profile_grid(ir+1)-profile_grid(ir))/(P.fbnow(ir+1)-P.fbnow(ir));
end
P.sail_bounds=[left right];
end
function [pr,cx]=center_one(z,i,idx,cross_grid,profile_grid,peak_search)
pr=nan(size(profile_grid));cx=NaN;
if ~isfinite(i),return;end
anchor=idx(i);
cand=find(abs(cross_grid-cross_grid(anchor))<=peak_search & isfinite(z));
if isempty(cand),return;end
[~,k]=max(z(cand));cx=cross_grid(cand(k));
pr=interp1(cross_grid-cx,z,profile_grid,'linear',NaN);
end
function crest_idx=track_continuous_crest(Z,coord,smooth_sigma_px,max_jump_m,continuity_penalty)
[ncoord,nsec]=size(Z);
crest_idx=nan(1,nsec);
if ncoord<2 || ~any(isfinite(Z(:))),return;end
step=abs(coord(2)-coord(1));
maxjump=max(1,round(max_jump_m/step));
valid=isfinite(Z);
fill=median(Z(valid));
Zfilled=Z;Zfilled(~valid)=fill;
Zs=imgaussfilt(Zfilled,smooth_sigma_px);
Zs(~valid)=-Inf;
score=-Inf(ncoord,nsec);
previous=zeros(ncoord,nsec,'uint16');
score(:,1)=Zs(:,1);
for j=2:nsec
    for i=1:ncoord
        if ~isfinite(Zs(i,j)),continue;end
        lo=max(1,i-maxjump);hi=min(ncoord,i+maxjump);
        candidates=(lo:hi)';
        candidate=score(candidates,j-1)-continuity_penalty*(abs(candidates-i)*step).^2;
        [best,kk]=max(candidate);
        if isfinite(best)
            score(i,j)=Zs(i,j)+best;
            previous(i,j)=uint16(candidates(kk));
        end
    end
end
[best,ii]=max(score(:,nsec));
if ~isfinite(best),return;end
crest_idx(nsec)=ii;
for j=nsec:-1:2
    prev=previous(crest_idx(j),j);
    if prev==0,break;end
    crest_idx(j-1)=double(prev);
end
end
