function d03_plot_allies_validation()
% Figure S3: Allie's Ridge Magnaprobe and ALS validation.
% Compares absolute Magnaprobe snow depth with ALS-derived accumulation
% since 7 January 2020 along three ridge transects.
% Displays eight selected transect visits and the ALS freeboard map.
%
% ALS profiles use a crest-centered +/-2 m ribbon.
% Sail boundaries are defined at modal freeboard + 0.45 m.
% Statistics are reported for the sail footprint and a fixed 30 m window.
% Bias is defined as ALS minus Magnaprobe.
%
% A2 measurements from 28 February and 10 April are excluded from the
% figure but retained in the exported statistics for further QC.
%
% Outputs:
%   figures/FigS3_AR_transect.png
%   processed/allies_validation/profile_validation_metrics.csv
close all;

%% Established settings

% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.00000;
sty.height       = 6.429;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 8.5;
sty.label        = 9;
sty.title        = 9;
sty.legend       = 8.5;
sty.panel        = 9;
sty.annotation   = 8.5;
sty.scaleTitle   = 7.5;
sty.scaleTick    = 7.5;
sty.transectLabel = 8.5;

here=fileparts(mfilename('fullpath'));
root=fileparts(here);
work_dir=fullfile(root,'processed','allies_validation');
ids={'A1','A2','A3'};
refdate=datetime(2020,1,7);
mapdate=datetime(2020,1,21);
mp_dates=[datetime(2020,1,17), datetime(2020,1,31), ...
          datetime(2020,2,12), datetime(2020,2,28), datetime(2020,4,10)];
% Rows A1/A2/A3; columns 17 Jan, 31 Jan, 12 Feb, 28 Feb, 10 Apr
% These are the verified script 07 / 17 ADDITIONAL MP offsets.
mp_along_offsets_m=[-12 -11 NaN -11 -12; ...
                     NaN NaN -10 -11 0; ...
                     NaN NaN -11 -11 -11];
main_halfwidth=2;          % 5 ALS cross-sections, +/-2 m
anchor_halfwidth=10;       % same reference crest anchoring as script 07
cross_grid=(-45:0.5:45)';
profile_grid=(-30:0.5:30)'; % keep computations intact; PLOT only +/-20 m
profile_xlim=[-20 20];     % a little wider than the fixed +/-15 m window
profile_ylim=[0 2.1];      % identical across all 10 visit panels
% Exact R1 Figure 3 colors
cMP=[0.0000 0.4470 0.7410];
cALS=[0.4660 0.6740 0.1880];

%% Read-only source datasets
als_file=fullfile(work_dir,'MP01_final_colocation.mat');
mp_file=fullfile(work_dir,'allies_magnaprobe_prepared.mat');
mode_file=fullfile(root,'processed','ALS_whole_scan_modal_freeboard.mat');
assert(isfile(als_file)&&isfile(mp_file),'Missing ALS/MP inputs. Run d01 and d02.');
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
    assert(isscalar(candidates),'Cannot uniquely find modal freeboard MAT file');
    mode_file=candidates{1};
end
map_colors=flipud(gray(256)); % ALS freeboard: LOW=white, HIGH=black
% Same Crameri buda colormap; find it regardless of current MATLAB folder.
buda_file = which('buda.mat');
if isempty(buda_file)
    candidates = {fullfile(here,'buda.mat'), ...
                  fullfile(root,'inputs','buda.mat'), ...
                  fullfile(root,'buda.mat')};
    for q=1:numel(candidates)
        if isfile(candidates{q}), buda_file=candidates{q}; break; end
    end
end
assert(~isempty(buda_file),'Cannot locate buda.mat (Crameri colormap).');
C=load(buda_file,'buda');
mp_map_colors=C.buda;
assert(size(mp_map_colors,2)==3 && size(mp_map_colors,1)>=2, ...
    'buda colormap must contain an N-by-3 RGB array.');
mp_map_scale_m=[0 1.5];
D=load(mp_file,'ref','icecs_anchor_xy','als_anchor_xy','rotation_deg');
Q=load(mp_file,'S_adjusted');S=Q.S_adjusted;
G=load(als_file,'x_ridge','y_ridge','scan_times','use_for_analysis');
MO=load(mode_file,'modal_freeboard','scan_times');
A=matfile(als_file);
xg=double(G.x_ridge(:)');yg=double(G.y_ridge(:));
times=G.scan_times(:);qc=logical(G.use_for_analysis(:));
i0=find(dateshift(times,'start','day')==refdate,1);
imap=find(dateshift(times,'start','day')==mapdate,1);
assert(~isempty(i0)&&~isempty(imap)&&qc(i0),'Missing 7 Jan reference or 21 Jan map');
Zref=double(A.Zridge_aligned(:,:,i0));
Zmap=double(A.Zridge_aligned(:,:,imap));

%% Presentation figure: 3 x 3 panels = map + 8 selected visits
f=figure('Color','w','Units','inches','Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
tl=tiledlayout(f,3,3,'TileSpacing','compact','Padding','none');
% (a) Grayscale 21 Jan ALS FREEBOARD, rotated 90 degrees CLOCKWISE.
% Map MP positions are reconstructed from the VERY SAME x_fixed and
% extra along-line offsets used for the 28 Feb profile panels below.
% Diagnostic 04 saves S_adjusted.x_als/y_als BEFORE the extra script-07
% offsets, so plotting those directly would displace dots relative to
% the profile colocation. Neither actual data nor registration is changed.
ax=nexttile(tl,1);hold(ax,'on');
contourf(ax,yg,-xg,Zmap',linspace(0,2,64),'LineStyle','none');
colormap(ax,map_colors);clim(ax,[0 2]);
xlim(ax,[-50 40]);
ylim(ax,[-40 40]);
xticks(ax,-50:10:40);
yticks(ax,-40:10:40);
R=[cosd(D.rotation_deg) -sind(D.rotation_deg); ...
   sind(D.rotation_deg) cosd(D.rotation_deg)];
mapLineColors=repmat([0.15 0.15 0.15],3,1);
map_icecs_x=cell(numel(ids),1);
for j=1:numel(ids)
    ir=find(strcmp({D.ref.id},ids{j}),1);
    assert(~isempty(ir),'Missing map line for %s',ids{j});
    xy0=[D.ref(ir).x(:),D.ref(ir).y(:)];
    xy=(R*(xy0'-D.icecs_anchor_xy(:)))'+D.als_anchor_xy(:)';
    plot(ax,xy(:,2),-xy(:,1),'Color',mapLineColors(j,:), ...
        'LineWidth',1.45,'HandleVisibility','off');
    k=find(strcmp({S.id},ids{j}) & [S.date]==datetime(2020,2,28),1);
    assert(~isempty(k),'Missing map MP points for %s',ids{j});
    % IMPORTANT: the extra shift below is the SAME mp_along_offsets_m(j,4)
    % later used in xmp=S.x_fixed-anchor-pa.crest_x+extra.
    icecs_x=double(S(k).x_fixed(:))+mp_along_offsets_m(j,4);
    snow=double(S(k).snow(:));
    good=isfinite(icecs_x)&isfinite(snow);
    icecs_x=icecs_x(good);snow=snow(good);
    map_icecs_x{j}=icecs_x;
    icecs_y=interp1(D.ref(ir).x(:),D.ref(ir).y(:),icecs_x, ...
        'linear','extrap');
    xy_mp=(R*([icecs_x';icecs_y']-D.icecs_anchor_xy(:)))' ...
          +D.als_anchor_xy(:)';
    val=max(mp_map_scale_m(1),min(mp_map_scale_m(2),snow));
    ind=1+round((size(mp_map_colors,1)-1)* ...
        (val-mp_map_scale_m(1))/diff(mp_map_scale_m));
    scatter(ax,xy_mp(:,2),-xy_mp(:,1),15,mp_map_colors(ind,:), ...
        'filled','MarkerEdgeColor','none','HandleVisibility','off');
    [~,ii]=max(xy(:,2));
    text(ax,xy(ii,2)+3,-xy(ii,1),ids{j}, ...
        'HorizontalAlignment','left','FontWeight','normal', ...
        'FontSize',sty.transectLabel,'Color',mapLineColors(j,:));
end
xlabel(ax,'y (m)','FontSize',sty.label);
ylabel(ax,'x (m)','FontSize',sty.label);
title(ax,'21 Jan ALS freeboard | 28 Feb MP positions', ...
    'FontWeight','normal','FontSize',sty.title);
set(ax,'FontSize',sty.tick,'TickDir','out','Box','on','Layer','top');
% Two compact, independent colour scales entirely INSIDE panel (a).
% True-colour image strips avoid assigning both quantities one colormap.
draw_inside_scale(ax,[-42 -14],[25.0 28.0],map_colors, ...
    [0 2],'ALS freeboard (m)',sty);
draw_inside_scale(ax,[7 35],[25.0 28.0],mp_map_colors, ...
    mp_map_scale_m,'MP snow depth (m)',sty);
set(ax,'YDir','normal'); % RGB inset strips must not reverse rotated map axes
text(ax,-0.11,1.08,'(a)','Units','normalized', ...
    'Clipping','off','FontSize',sty.panel,'FontWeight','normal');
% Transect visits in chronological order.
visits=struct('Transect',{},'MPDate',{},'ALSDate',{},'MPX',{},'MPH',{}, ...
    'ALSX',{},'ALSH',{},'SailLeft',{},'SailRight',{},'SailBias',{}, ...
    'WindowBias',{},'SailR2',{},'WindowR2',{},'PatternR',{}, ...
    'SailN',{},'WindowN',{},'SailR',{},'WindowR',{}, ...
    'SailR2Corr',{},'WindowR2Corr',{});
for k=1:numel(mp_dates)
    mdate=mp_dates(k);
    for j=1:numel(ids)
        si=find(strcmp({S.id},ids{j})&[S.date]==mdate,1);
        if isempty(si),continue;end
        assert(isfinite(mp_along_offsets_m(j,k)),'Missing saved along-line MP offset');
        % Identical ALS date-selection policy to diagnostic_17:
        % QC first; prefer a 0..7 day later scan, otherwise nearest QC.
        lag=days(times-mdate);
        eligible=find(lag>=-14 & lag<=15 & times>refdate);
        eq=eligible(qc(eligible));
        assert(~isempty(eq),'No QC ALS survey for MP %s',datestr(mdate));
        preferred=eq(lag(eq)>=0 & lag(eq)<=7);
        if ~isempty(preferred)
            [~,ind]=min(lag(preferred));ix=preferred(ind);
        else
            [~,ind]=min(abs(lag(eq)));ix=eq(ind);
        end
        now_date=dateshift(times(ix),'start','day');
        assert(~isempty(ix)&&qc(ix),'ALS missing or failed QC: %s',datestr(now_date));
        im=find(dateshift(MO.scan_times(:),'start','day')==now_date,1);
        assert(~isempty(im),'Missing modal freeboard: %s',datestr(now_date));
        threshold=double(MO.modal_freeboard(im))+0.45;
        sy=year(times(ix));if month(times(ix))<8,sy=sy-1;end
        rho_s=239.78+0.35*days(times(ix)-datetime(sy,8,1));
        factor=1024/(1024-rho_s);
        Znow=double(A.Zridge_aligned(:,:,ix));
        pa=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            anchor_halfwidth,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        P=compute_one(ids{j},D,xg,yg,Zref,Znow,cross_grid,profile_grid, ...
            main_halfwidth,1,[0 0],[-18 18],1.5,2,0.15,2,0.5,factor,threshold);
        assert(isfinite(pa.crest_x)&&P.nsections>0,'Bad crest/slices for %s %s', ...
            ids{j},datestr(mdate));
        xmp=double(S(si).x_fixed(:))-D.icecs_anchor_xy(1) ...
             -pa.crest_x+mp_along_offsets_m(j,k);
        hmp=double(S(si).snow(:));
        ok=isfinite(xmp)&isfinite(hmp);xmp=xmp(ok);hmp=hmp(ok);
        [xmp,ii]=sort(xmp);hmp=hmp(ii);
        if mdate==datetime(2020,2,28)
            % Same map points must give exactly the same 28 Feb along-line
            % positions once the +/-10m reference crest is subtracted.
            x_from_map=sort(map_icecs_x{j}-D.icecs_anchor_xy(1)-pa.crest_x);
            assert(numel(x_from_map)==numel(xmp) && ...
                max(abs(x_from_map(:)-xmp(:)))<1e-8, ...
                'Map and profile colocation differ for %s (28 Feb)',ids{j});
        end
        hpred=interp1(P.x,P.snow,xmp,'linear',NaN);
        common=isfinite(hpred)&isfinite(hmp);
        rr=NaN;
        if nnz(common)>=3&&std(hpred(common))>0&&std(hmp(common))>0
            cr=corrcoef(hpred(common),hmp(common));rr=cr(1,2);
        end
        % Footprint mean biases from diagnostic_17 (NOT mean paired residual).
        sail_bias=footprint_mean_bias(xmp,hmp,P.x,P.snow,P.sail_bounds);
        window_bias=footprint_mean_bias(xmp,hmp,P.x,P.snow,[-15 15]);
        assert(isfinite(sail_bias)&&isfinite(window_bias), ...
            'Insufficient footprint points: %s %s',ids{j},datestr(mdate));
        [sR,sR2Corr,sR2Skill,~,sN,~]=score_domain( ...
            xmp,hmp,P.x,P.snow,P.sail_bounds);
        [wR,wR2Corr,wR2Skill,~,wN,~]=score_domain( ...
            xmp,hmp,P.x,P.snow,[-15 15]);
        visits(end+1)=struct('Transect',string(ids{j}), ...
            'MPDate',mdate,'ALSDate',now_date,'MPX',xmp,'MPH',hmp, ...
            'ALSX',P.x,'ALSH',P.snow,'SailLeft',P.sail_bounds(1), ...
            'SailRight',P.sail_bounds(2),'SailBias',sail_bias, ...
            'WindowBias',window_bias,'SailR2',sR2Skill, ...
            'WindowR2',wR2Skill,'SailR',sR,'WindowR',wR, ...
            'SailR2Corr',sR2Corr,'WindowR2Corr',wR2Corr, ...
            'PatternR',rr,'SailN',sN,'WindowN',wN); %#ok<AGROW>
    end
end
assert(numel(visits)==10,'Expected 10 MP transect visits, found %d',numel(visits));
% Exclude the two A2 visits pending QC; retain their metrics in the CSV.
plot_mask=true(1,numel(visits));
for i=1:numel(visits)
    if visits(i).Transect=="A2" && ...
            (visits(i).MPDate==datetime(2020,2,28) || ...
             visits(i).MPDate==datetime(2020,4,10))
        plot_mask(i)=false;
    end
end
plot_indices=find(plot_mask);
assert(numel(plot_indices)==8,'Expected eight presentation profiles');
for p=1:numel(plot_indices)
    i=plot_indices(p);
    V=visits(i);
    tile=p+1;
    ax=nexttile(tl,tile);hold(ax,'on');
    % Same RAW, x-sorted Magnaprobe points as diagnostic_07: no smoothing.
    hMP=plot(ax,V.MPX,V.MPH,'-','Color',cMP,'LineWidth',1.70);
        hALS=plot(ax,V.ALSX,V.ALSH,'--','Color',cALS,'LineWidth',1.85);
    xlim(ax,profile_xlim);ylim(ax,profile_ylim);
    xticks(ax,-20:10:20);yticks(ax,0:0.5:2);
    title(ax,sprintf('%s: MP %s, ALS %s',char(V.Transect), ...
    datestr(V.MPDate,'dd mmm'),datestr(V.ALSDate,'dd mmm')), ...
    'FontWeight','normal','FontSize',sty.title);
    letter=char('a'+p);
    text(ax,-0.08,1.08,sprintf('(%s)',letter), ...
        'Units','normalized','Clipping','off','FontSize',sty.panel,'FontWeight','normal');
    % Only two matched-footprint statistics, R1-style Pearson r and bias.
    info=sprintf(['Sail: r = %.2f, bias = %+.0f cm\n' ...
              '30 m window: r = %.2f, bias = %+.0f cm'], ...
    V.SailR,100*V.SailBias,V.WindowR,100*V.WindowBias);
    text(ax,0.035,0.965,info,'Units','normalized', ...
        'VerticalAlignment','top','FontSize',sty.annotation, ...
        'Color',[0.10 0.10 0.10]); % NO background rectangle
    set(ax,'FontSize',sty.tick,'Box','on','TickDir','out','Layer','top');
    if p==1
        leg=legend(ax,[hMP hALS], ...
            {'Magnaprobe depth','ALS accumulation'}, ...
            'Location','east','Box','off','FontSize',sty.legend);
        leg.ItemTokenSize=[18 8];
    end
    if tile>=7
        xlabel(ax,'Distance from reference crest (m)','FontSize',sty.label);
    end
    if p==1 || mod(tile-1,3)==0
        ylabel(ax,'Snow depth / accumulation (m)','FontSize',sty.label);
    end
end
fprintf(['Figure displays 8 visits. A2 28 Feb and 10 Apr were OMITTED ' ...
    'FROM DISPLAY ONLY; retain these observations for independent QC.\n']);
fig_dir=fullfile(root,'figures');
out_dir=work_dir;
if ~isfolder(fig_dir),mkdir(fig_dir);end
if ~isfolder(out_dir),mkdir(out_dir);end
figname=fullfile(fig_dir,'FigS3_AR_transect.png');
exportgraphics(f,figname,'Resolution',sty.dpi);
% Save only scalar metrics; no cell vectors in summary CSV.
N=numel(visits);
Transect=strings(N,1);MPDate=NaT(N,1);ALSDate=NaT(N,1);
SailR=nan(N,1);SailR2_corr=nan(N,1);SailR2_skill=nan(N,1);
SailBias_m=nan(N,1);SailN=nan(N,1);
WindowR=nan(N,1);WindowR2_corr=nan(N,1);WindowR2_skill=nan(N,1);
WindowBias_m=nan(N,1);WindowN=nan(N,1);
ProfileR=nan(N,1);
for i=1:N
    V=visits(i);
    Transect(i)=V.Transect;MPDate(i)=V.MPDate;ALSDate(i)=V.ALSDate;
    SailR(i)=V.SailR;SailR2_corr(i)=V.SailR2Corr;SailR2_skill(i)=V.SailR2;
    SailBias_m(i)=V.SailBias;SailN(i)=V.SailN;
    WindowR(i)=V.WindowR;WindowR2_corr(i)=V.WindowR2Corr;
    WindowR2_skill(i)=V.WindowR2;WindowBias_m(i)=V.WindowBias;
    WindowN(i)=V.WindowN;ProfileR(i)=V.PatternR;
end
summary=table(Transect,MPDate,ALSDate,ProfileR, ...
    SailR,SailR2_corr,SailR2_skill,SailBias_m,SailN, ...
    WindowR,WindowR2_corr,WindowR2_skill,WindowBias_m,WindowN);
writetable(summary,fullfile(out_dir,'profile_validation_metrics.csv'));
fprintf('Created %s\n',figname);
disp(summary);
end
function bias=footprint_mean_bias(xmp,hmp,xals,hals,bounds)
% Direct reproduction of diagnostic_17 mean bias (ALS mean - MP mean).
bias=NaN;
if ~all(isfinite(bounds))||bounds(2)<=bounds(1),return;end
inmp=xmp>=bounds(1)&xmp<=bounds(2)&isfinite(hmp);
inals=xals>=bounds(1)&xals<=bounds(2)&isfinite(hals);
if nnz(inmp)>=3 && nnz(inals)>=3
    bias=mean(hals(inals))-mean(hmp(inmp));
end
end

function draw_inside_scale(ax,xrange,yrange,colors,value_range,captionText,sty)
% A horizontal RGB scale inside existing axes; doesn't alter colormap/clim.
x0=xrange(1);x1=xrange(2);y0=yrange(1);y1=yrange(2);
% Pale backing keeps both the labels and bars legible over grayscale ALS.
patch(ax,[x0-2.5 x1+2.5 x1+2.5 x0-2.5], ...
    [y0-9 y0-9 y1+8 y1+8],[1 1 1], ...
    'FaceAlpha',0.90,'EdgeColor','none','HandleVisibility','off');
n=size(colors,1);
strip=repmat(reshape(colors,[1 n 3]),[4 1 1]);
image(ax,'XData',[x0 x1],'YData',[y0 y1],'CData',strip, ...
    'HandleVisibility','off');
plot(ax,[x0 x1 x1 x0 x0],[y0 y0 y1 y1 y0],'-', ...
    'Color',[0.15 0.15 0.15],'LineWidth',0.7,'HandleVisibility','off');
text(ax,(x0+x1)/2,y1+1.1,captionText,'FontSize',sty.scaleTitle,'Color',[0.08 0.08 0.08], ...
    'HorizontalAlignment','center','VerticalAlignment','bottom','Interpreter','none');
fmt='%.2g';
text(ax,x0,y0-0.9,sprintf(fmt,value_range(1)), ...
    'FontSize',sty.scaleTick,'HorizontalAlignment','left','VerticalAlignment','top');
text(ax,(x0+x1)/2,y0-0.9,sprintf(fmt,mean(value_range)), ...
    'FontSize',sty.scaleTick,'HorizontalAlignment','center','VerticalAlignment','top');
text(ax,x1,y0-0.9,sprintf(fmt,value_range(2)), ...
    'FontSize',sty.scaleTick,'HorizontalAlignment','right','VerticalAlignment','top');
end
function [r,r2corr,r2skill,rmse,n,bias]=score_domain(xm,hm,xals,hals,bounds)
% r/r^2 = Pearson pattern statistics; r2skill = 1 - SSE/SST.
% Raw MP values are used. No presentation smoothing affects metrics.
r=NaN;r2corr=NaN;r2skill=NaN;rmse=NaN;n=0;bias=NaN;
if ~all(isfinite(bounds))||bounds(2)<=bounds(1),return;end
mask=isfinite(xm)&isfinite(hm)&xm>=bounds(1)&xm<=bounds(2);
if nnz(mask)<3,return;end
pred=interp1(xals,hals,xm(mask),'linear',NaN);
obs=hm(mask);ok=isfinite(pred)&isfinite(obs);
n=nnz(ok);if n<3,return;end
pred=pred(ok);obs=obs(ok);
d=pred-obs;bias=mean(d);rmse=sqrt(mean(d.^2));
if std(pred)>0&&std(obs)>0
    rr=corrcoef(pred,obs);r=rr(1,2);r2corr=r^2;
end
den=sum((obs-mean(obs)).^2);
if den>1e-9,r2skill=1-sum(d.^2)/den;end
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
function [r2,rmse,n,bias]=score_07_profile(xm,hm,x_als,y_als)
% Identical to score_profile in diagnostic_07.
model=interp1(x_als,y_als,xm,'linear',NaN);
ok=isfinite(model)&isfinite(hm);
n=nnz(ok);r2=NaN;rmse=NaN;bias=NaN;
if n<3,return;end
d=model(ok)-hm(ok);
bias=mean(d);
rmse=sqrt(mean(d.^2));
o=hm(ok);
denom=sum((o-mean(o)).^2);
if denom>1e-9,r2=1-sum(d.^2)/denom;end
end
