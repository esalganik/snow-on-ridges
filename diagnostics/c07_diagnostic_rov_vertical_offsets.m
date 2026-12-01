function c07_diagnostic_rov_vertical_offsets()
% C07: Read-only diagnostic of the vertical corrections applied to R1 ROV draft.
% Run from any folder after adding the CLEAN project's scripts/ to the path.
% Creates figures in memory only. NO output files are created or changed.
%
% Uses EXISTING processed ROV grids and keel-edge indices, so it does not
% reprocess the raw data. It compares uncorrected and corrected draft using
% IDENTICAL detected keel boundaries; this isolates the vertical-offset effect.
%
% IMPORTANT: The background-flank comparison is DIAGNOSTIC ONLY. It does not
% prove how the historical offsets were originally derived or calibrated.
root = fileparts(fileparts(mfilename('fullpath')));
rovPath = fullfile(root,'processed','r1_rov_registered_rebuilt.mat');
metPath = fullfile(root,'processed','r1_keel_metrics.mat');
assert(isfile(rovPath), 'Missing %s. Run run_fig2_fig3 first.',rovPath);
assert(isfile(metPath), 'Missing %s. Run run_fig2_fig3(''fig2'') first.',metPath);
R = load(rovPath,'d_fr_reg','x_rov_reg','y_rov_reg','t_ROV');
K = load(metPath,'min_left_idx','min_right_idx','keel_draft_mean');
D = R.d_fr_reg; x = R.x_rov_reg(:)'; dates = R.t_ROV(:);
[nY,nX,nScan] = size(D);
assert(nScan==10 && size(K.min_left_idx,1)==nY && ...
    size(K.min_left_idx,2)==nScan && size(K.min_right_idx,2)==nScan, ...
    'Unexpected ROV or keel-metrics dimensions.');
cor = [0 .03 .375 -.1075 .4 .4 .0375 -.04 -.1575 .10];
filter = ones(6)/36;  % Same smoothing as c04_keel_metrics / c05_figure2
% Report *positive* downward ice draft, not negative z profile values.
rawKeel = nan(nScan,1); correctedKeel = nan(nScan,1);
rawBackground = nan(nScan,1); correctedBackground = nan(nScan,1);
nKeel = zeros(nScan,1);
% Explicit background sample region; NOT used by the historical algorithm.
% Excludes the crest region and avoids grid edges.
bg = (x >= -65 & x <= -35) | (x >= 25 & x <= 55);
for i = 1:nScan
    uncorrected = conv2(D(:,:,i),filter,'same');
    corrected = conv2(D(:,:,i)+cor(i),filter,'same');
    vals0 = nan(nY,1); vals1 = nan(nY,1);
    for j = 1:nY
        l = K.min_left_idx(j,i); r = K.min_right_idx(j,i);
        if ~isfinite(l) || ~isfinite(r), continue; end
        l = round(l); r = round(r);
        if l<1 || r>nX || r<=l, continue; end
        a = uncorrected(j,l:r); b = corrected(j,l:r);
        if any(isfinite(a)) && any(isfinite(b))
            vals0(j) = mean(a,'omitnan');
            vals1(j) = mean(b,'omitnan');
        end
    end
    nKeel(i) = nnz(isfinite(vals0) & isfinite(vals1));
    rawKeel(i) = mean(vals0,'omitnan');
    correctedKeel(i) = mean(vals1,'omitnan');
    a = uncorrected(:,bg); b = corrected(:,bg);
    rawBackground(i) = median(a(:),'omitnan');
    correctedBackground(i) = median(b(:),'omitnan');
end
% Cross-check that our corrected result reproduces the existing keel metric.
expected = -K.keel_draft_mean(:);  % c04 stores mean of negative draft (z)
maxDifference = max(abs(correctedKeel-expected),[],'omitnan');
assert(isfinite(maxDifference) && maxDifference<1e-8, ...
    'Corrected keel draft mismatch vs c04 metrics (max %.4g m).',maxDifference);

% Compare the same robust regression used in Figure 2.
valid = isfinite(rawKeel) & isfinite(correctedKeel) & ~isnat(dates);
t0 = dates(find(valid,1,'first'));
tdays = days(dates(valid)-t0);
pRaw = robustfit(tdays,rawKeel(valid),'bisquare');
pCorr = robustfit(tdays,correctedKeel(valid),'bisquare');
% The original Figure 2 derives its displayed 0.13 m change over these two dates.
plotIndices = [1 5 8];
intervalDays = days(dates(plotIndices(end))-dates(plotIndices(1)));
rawChange = pRaw(2)*intervalDays;
corrChange = pCorr(2)*intervalDays;

fprintf('\n=== C07: R1 ROV VERTICAL-OFFSET DIAGNOSTIC (READ ONLY) ===\n');
fprintf('Keel means use the SAME detected boundaries in both scenarios.\n');
fprintf('Background bands for contextual check: [-65,-35] and [25,55] m.\n');
fprintf('Date         Offset   Raw keel  Corrected keel  Raw flank  Corr flank  N rows\n');
for i=1:nScan
 fprintf('%s  %+7.3f  %8.3f  %12.3f  %9.3f  %10.3f  %d\n', ...
   datestr(dates(i),'dd-mmm-yyyy'),cor(i),rawKeel(i),correctedKeel(i), ...
   rawBackground(i),correctedBackground(i),nKeel(i));
end
fprintf('Corrected draft vs c04: max discrepancy %.3g m (expected ~0)\n', maxDifference);
fprintf('Robust slope WITHOUT offsets: %+.4f m/day; trend over %d d: %+.3f m\n', ...
    pRaw(2),round(intervalDays),rawChange);
fprintf('Robust slope WITH offsets:    %+.4f m/day; trend over %d d: %+.3f m\n', ...
    pCorr(2),round(intervalDays),corrChange);
fprintf('Offset-related difference in trend: %+.3f m\n',corrChange-rawChange);
fprintf('Caution: uncorrected draft is NOT necessarily physically calibrated.\n');
fprintf('This sensitivity test does NOT identify the offsets'' original derivation.\n');
fprintf('No files were saved or modified.\n\n');

fig=figure('Color','w','Name','C07 | R1 ROV vertical corrections (read only)', ...
    'Units','inches','Position',[1 1 11 7.5]);
T=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');

ax=nexttile(T,1);
% Use survey indices for bars: two distinct ROV datasets share 28 Jan.
bar(ax,1:nScan,cor,0.65); yline(ax,0,':'); grid(ax,'on');
ylabel(ax,'Applied draft offset (m)'); title(ax,'(a) Survey-specific vertical corrections');
xticks(ax,1:nScan);
scanLabels = cellstr(datestr(dates,'dd mmm'));
scanLabels{6} = '28 Jan HR';
xticklabels(ax,scanLabels);
xtickangle(ax,45);
xlim(ax,[0.4 nScan+0.6]);

ax=nexttile(T,2); hold(ax,'on');
plot(ax,dates,rawKeel,'o-','LineWidth',1.2,'DisplayName','No vertical offsets');
plot(ax,dates,correctedKeel,'s-','LineWidth',1.2,'DisplayName','With published-script offsets');
plot(ax,dates(valid),pRaw(1)+pRaw(2)*tdays,'--','LineWidth',1.2,'HandleVisibility','off');
plot(ax,dates(valid),pCorr(1)+pCorr(2)*tdays,'--','LineWidth',1.2,'HandleVisibility','off');
grid(ax,'on'); legend(ax,'Location','best'); xtickformat(ax,'dd MMM');
ylabel(ax,'Mean keel draft (m, positive downward)');
title(ax,sprintf('(b) Keel trend, same edge positions | %.0f d: %+.2f vs %+.2f m', ...
  intervalDays,rawChange,corrChange));

ax=nexttile(T,3); hold(ax,'on');
plot(ax,dates,rawBackground,'o-','LineWidth',1.2,'DisplayName','No vertical offsets');
plot(ax,dates,correctedBackground,'s-','LineWidth',1.2,'DisplayName','With vertical offsets');
grid(ax,'on'); legend(ax,'Location','best'); xtickformat(ax,'dd MMM');
ylabel(ax,'Median background-band draft (m)');
title(ax,'(c) Background-band consistency (diagnostic, not calibration)');

ax=nexttile(T,4);
plot(ax,dates,correctedKeel-rawKeel,'o-','LineWidth',1.2); hold(ax,'on');
plot(ax,dates,cor(:),'k--','LineWidth',1); grid(ax,'on'); xtickformat(ax,'dd MMM');
ylabel(ax,'Corrected minus raw mean keel draft (m)');
title(ax,'(d) Direct effect on keel mean');
legend(ax,{'Measured difference','Applied offset'},'Location','best');
sgtitle(T,'R1 ROV draft corrections — sensitivity of level reference and keel-deepening trend');
end
