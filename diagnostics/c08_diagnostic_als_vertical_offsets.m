function c08_diagnostic_als_vertical_offsets()
% C08: Read-only sensitivity analysis of the R1 ALS vertical corrections.
% Place in CLEAN/scripts/. Run c08_diagnostic_als_vertical_offsets from MATLAB.
% Reads processed/r1_als_aligned_rebuilt.mat ONLY; creates figures in memory.
% NO source files are rewritten and NOTHING is saved.
%
% Original c01_import_als corrections are -0.68 m (12 Nov 2019) and
% -0.33 m (19 Nov 2019). "Without offsets" below reverses those additions
% on the already aligned data. This is a sensitivity test, NOT a claim that
% the resulting heights are better calibrated.
%
% For the snow calculation, crest detection and row selection are held
% fixed at the corrected-data values (as in c05_figure2). This isolates
% the additive offsets from changes in the ridge-detection algorithm.

root = fileparts(fileparts(mfilename('fullpath')));
fn = fullfile(root,'processed','r1_als_aligned_rebuilt.mat');
assert(isfile(fn), 'Missing %s. Run run_fig2_fig3 first.',fn);
S = load(fn,'fb_fr_aligned','t','h_mod','x_reg','y_reg');
F = S.fb_fr_aligned;
dates = S.t(:); modes = S.h_mod(:); x = S.x_reg(:)'; y = S.y_reg(:);
[ny,nx,ns] = size(F);
assert(ns==12 && ny==numel(y) && nx==numel(x) && numel(dates)==12, ...
    'Unexpected ALS series dimensions. Expected twelve 0.5-m R1 scans.');
assert(abs(median(diff(x)) - 0.5)<1e-8, 'Unexpected ALS grid spacing.');
assert(dates(1)==datetime(2019,11,12) && dates(2)==datetime(2019,11,19) ...
    && dates(end)==datetime(2020,2,27), 'Unexpected scan order.');

cor = [-0.68; -0.33; zeros(ns-2,1)];
U = F;  % Undo the source-file offsets; keep ALL horizontal alignments.
for k=1:ns
    U(:,:,k) = F(:,:,k)-cor(k);
end

% Background regions, away from the detected sail, for contextual checking.
% These x-bands are independent diagnostic choices, NOT the historical
% source of the offsets and NOT a proven invariant level-ice reference.
bg = (x>=-40 & x<=-25) | (x>=25 & x<=40);
medRaw = nan(ns,1); medCorr = nan(ns,1);
% Fixed 0.01-m bin edges for directly comparable histogram modes.
% Use the same background pixels in both scenarios, for all dates.
modeRaw = nan(ns,1); modeCorr = nan(ns,1);
modeEdges = -1.00:0.01:4.00;
modeCenters = (modeEdges(1:end-1)+modeEdges(2:end))/2;
for k=1:ns
    a=U(:,bg,k); b=F(:,bg,k);
    medRaw(k) = median(a(:),'omitnan');
    medCorr(k) = median(b(:),'omitnan');
    countRaw = histcounts(a(isfinite(a)),modeEdges);
    countCorr = histcounts(b(isfinite(b)),modeEdges);
    if any(countRaw), [~,im] = max(countRaw); modeRaw(k) = modeCenters(im); end
    if any(countCorr), [~,im] = max(countCorr); modeCorr(k) = modeCenters(im); end
end

% Replicate the c05_figure2 crest selection for the CORRECTED series.
% c05 averages crest-centered profiles by scan; threshold is h_mod+0.6m.
% Use the SAME selected rows and crest coordinate for the uncorrected
% scenario so that only the vertical offsets vary.
xCenter = x-mean(x); crestMask = (x>=-10 & x<=10);
profCorr = nan(ns,nx); profRaw = nan(ns,nx);
acceptedRows = zeros(ns,1);
% For each accepted section, record the maximum within the +/-10-m crest
% search. The peak LOCATION and accepted sections are defined by the
% corrected data and held fixed in the offset-undone sensitivity test.
peakCorrMean = nan(ns,1);
peakRawMean = nan(ns,1);
for k=1:ns
    sumCorr = nan(ny,nx); sumRaw = nan(ny,nx);
    m=0;
    peakListCorr = nan(ny,1); peakListRaw = nan(ny,1);
    for j=1:ny
        z=F(j,:,k);
        if all(isnan(z)), continue; end
        q=z; q(~crestMask)=-Inf;
        [peak,ix]=max(q);
        if ~(isfinite(peak) && peak>modes(k)+0.6), continue; end
        deltaX=x(ix);
        shiftedX=x-deltaX;
        m=m+1;
        peakListCorr(m) = peak;
        peakListRaw(m) = U(j,ix,k);
        sumCorr(m,:)=interp1(shiftedX,z,xCenter,'linear',NaN);
        sumRaw(m,:)=interp1(shiftedX,U(j,:,k),xCenter,'linear',NaN);
    end
    acceptedRows(k)=m;
    if m>0
        peakCorrMean(k)=mean(peakListCorr(1:m),'omitnan');
        peakRawMean(k)=mean(peakListRaw(1:m),'omitnan');
        profCorr(k,:)=mean(sumCorr(1:m,:),1,'omitnan');
        profRaw(k,:)=mean(sumRaw(1:m,:),1,'omitnan');
    end
end

% Use same Mallett seasonal snow-density law as c05_figure2.
rhoW=1024;
hydro = nan(ns,1);
visibleCorr=nan(ns,1); snowCorr=nan(ns,1);
visibleRaw=nan(ns,1); snowRaw=nan(ns,1);
within=abs(xCenter)<=15; x30=xCenter(within);
for k=2:ns
    yy=year(dates(k));
    if month(dates(k))<8, yy=yy-1; end
    ds=days(dates(k)-datetime(yy,8,1));
    rhoS=239.78 + 0.35*ds;
    hydro(k)=rhoW/(rhoW-rhoS);
    dc=profCorr(k,:)-profCorr(1,:);
    du=profRaw(k,:)-profRaw(1,:);
    vc=max(dc(within),0); vu=max(du(within),0);
    if all(isfinite(vc))
        visibleCorr(k)=trapz(x30,vc)/30;
        snowCorr(k)=visibleCorr(k)*hydro(k);
    end
    if all(isfinite(vu))
        visibleRaw(k)=trapz(x30,vu)/30;
        snowRaw(k)=visibleRaw(k)*hydro(k);
    end
end
% Note: the uncorrected result is NOT an alternative calibrated estimate;
% it isolates the very large effect of shifting the first reference scan.

fprintf('\n=== C08: ALS VERTICAL-OFFSET DIAGNOSTIC (READ ONLY) ===\n');
fprintf('Undo offsets: 12 Nov %+0.2f m, 19 Nov %+0.2f m; rest zero.\n',cor(1),cor(2));
fprintf('All horizontal alignments and corrected-data crest locations fixed.\n');
fprintf('Background x bands: [-40,-25] and [25,40] m (diagnostic only).\n');
fprintf('Histogram modes: 0.01-m fixed bins; same background pixels on all dates.\n');
fprintf('Mean crests: maxima within +/-10 m for SAME corrected-data sections.\n');
fprintf('Date          Offset   Mode raw  Mode corr   Median raw  Median corr  Crest raw  Crest corr  Rows\n');
for k=1:ns
    fprintf('%s   %+6.2f    %7.3f    %7.3f     %7.3f      %7.3f     %7.3f     %7.3f    %3d\n', ...
        datestr(dates(k),'dd-mmm-yyyy'),cor(k),modeRaw(k),modeCorr(k), ...
        medRaw(k),medCorr(k),peakRawMean(k),peakCorrMean(k),acceptedRows(k));
end
fprintf('\n30-m snow accumulation from c05-style crest-aligned mean profiles:\n');
fprintf('Visit date     Corr visible   Corr hydro    Undo visible   Undo hydro   Hydro difference\n');
for k=2:ns
    fprintf('%s       %7.3f       %7.3f       %7.3f       %7.3f       %+7.3f\n', ...
        datestr(dates(k),'dd-mmm-yyyy'),visibleCorr(k),snowCorr(k), ...
        visibleRaw(k),snowRaw(k),snowCorr(k)-snowRaw(k));
end
fprintf('\n27 Feb reference comparison: corrected visible %.3f m, corrected hydro %.3f m.\n', ...
    visibleCorr(end),snowCorr(end));
fprintf('Compare with c05 Figure 2 reference: 0.148 m and 0.213 m.\n');
fprintf('The zero-offset scenario is only a sensitivity experiment.\n');
fprintf('It cannot establish the source or correctness of the offsets.\n');
fprintf('NO files were saved or modified.\n\n');

figure('Name','C08 | ALS vertical correction sensitivity (read-only)', ...
    'Color','w','Units','inches','Position',[1 1 13 11]);
T=tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

ax=nexttile(T,1);
bar(ax,1:ns,cor,0.7); yline(ax,0,':'); grid(ax,'on');
xlim(ax,[.4 ns+.6]); xticks(ax,1:ns);
xticklabels(ax,cellstr(datestr(dates,'dd mmm'))); xtickangle(ax,45);
ylabel(ax,'Applied freeboard offset (m)');
title(ax,'(a) Vertical corrections in c01');

ax=nexttile(T,2); hold(ax,'on');
plot(ax,dates,modeRaw,'o-','LineWidth',1.2,'DisplayName','Offsets undone');
plot(ax,dates,modeCorr,'s-','LineWidth',1.2,'DisplayName','As processed');
plot(ax,dates,modes,'k:','LineWidth',1.1, ...
    'DisplayName','c02 reference modes (fixed)');
grid(ax,'on'); legend(ax,'Location','best'); xtickformat(ax,'dd MMM');
ylabel(ax,'Modal freeboard (m)');
title(ax,'(b) Histogram mode of surrounding scene (0.01-m bins)');

ax=nexttile(T,3); hold(ax,'on');
plot(ax,dates,medRaw,'o-','LineWidth',1.2,'DisplayName','Offsets undone');
plot(ax,dates,medCorr,'s-','LineWidth',1.2,'DisplayName','As processed');
grid(ax,'on'); legend(ax,'Location','best'); xtickformat(ax,'dd MMM');
ylabel(ax,'Median freeboard (m)');
title(ax,'(c) Surrounding-scene median, same x bands');

ax=nexttile(T,4); hold(ax,'on');
plot(ax,dates,peakRawMean,'o-','LineWidth',1.2,'DisplayName','Offsets undone');
plot(ax,dates,peakCorrMean,'s-','LineWidth',1.2,'DisplayName','As processed');
grid(ax,'on'); legend(ax,'Location','best'); xtickformat(ax,'dd MMM');
ylabel(ax,'Mean cross-section crest freeboard (m)');
title(ax,sprintf('(d) Mean section crest freeboard (+/-10 m; %d-%d rows)', ...
    min(acceptedRows),max(acceptedRows)));

ax=nexttile(T,5); hold(ax,'on');
plot(ax,xCenter,profCorr(1,:),'LineWidth',1.4,'DisplayName','12 Nov processed');
plot(ax,xCenter,profRaw(1,:),'--','LineWidth',1.2,'DisplayName','12 Nov offsets undone');
plot(ax,xCenter,profCorr(end,:),'LineWidth',1.4,'DisplayName','27 Feb (unchanged)');
xlim(ax,[-25 25]); grid(ax,'on'); legend(ax,'Location','best');
xlabel(ax,'Distance from detected crest (m)');
ylabel(ax,'Mean ALS freeboard (m)');
title(ax,'(e) Crest-centered profiles, identical geometry');

ax=nexttile(T,6); hold(ax,'on');
plot(ax,dates(2:end),snowCorr(2:end),'s-','LineWidth',1.4, ...
    'DisplayName','Published processing (offsets applied)');
plot(ax,dates(2:end),snowRaw(2:end),'o--','LineWidth',1.3, ...
    'DisplayName','Offsets undone (sensitivity only)');
grid(ax,'on'); xtickformat(ax,'dd MMM');
ylabel(ax,'Hydrostatic positive accumulation (m)');
title(ax,'(f) 30-m accumulation relative to 12 Nov');
legend(ax,'Location','best');
sgtitle(T,'R1 ALS vertical corrections: background and crest freeboard');
end
