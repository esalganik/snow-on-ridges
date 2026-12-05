function Stats = diagnostic_regional_sail_morphology_by_height()
% DIAGNOSTIC_REGIONAL_SAIL_MORPHOLOGY_BY_HEIGHT
% Regional ALS surveys: characteristic spacing, mean sail height and
% original/corrected mean sail width for three CURRENT-height classes:
%   All sails (H >= 0.6 m), 0.6 <= H < 1 m, H >= 1 m.
%
% Input: processed/regional/
%   regional_minimum_width_all_scans_masked_fullscan_mode.mat (A14)
% Uses the existing masked A1 transect lengths; no reprocessing or saving.
%
% IMPORTANT: spacing below is CHARACTERISTIC spacing = L_valid / N,
% not the mean of individual distances between consecutive crests.
% For a height class the denominator counts only crossings in that class,
% while L_valid remains the full valid survey-transect length.
% Heights and characteristic spacing use all accepted A1 crossings.
% Original/corrected widths use the SAME A14 width-QC passing crossings.
% This prevents a changed width sample from biasing the comparison.
% Reports percent reduction in mean width, including pooled crossing-weighted
% means for all 15 surveys (each accepted crossing has equal weight).

root = fileparts(fileparts(mfilename('fullpath')));
inputFile = fullfile(root,'processed','regional', ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');
assert(isfile(inputFile), 'Run a14_reproduce_regional_minimum_widths first:\n%s', inputFile);
A = load(inputFile, 'CorrectedCrossings', 'DirectionalStatsA1', 'ScanSummaryA1');
assert(isfield(A,'CorrectedCrossings') && isfield(A,'DirectionalStatsA1') ...
    && isfield(A,'ScanSummaryA1'), 'A14 file is missing required tables.');
C = A.CorrectedCrossings;
D = A.DirectionalStatsA1;
S = A.ScanSummaryA1;
assert(istable(C) && istable(D) && istable(S), 'Expected A14 tables.');
assert(all(ismember({'ScanIndex','Height_m','WidthFixed_m','WidthMin_m','QCPass'}, ...
    C.Properties.VariableNames)), 'A14 corrected crossing fields are missing.');
assert(all(ismember({'ScanIndex','TransectLength_km'}, ...
    D.Properties.VariableNames)), 'A1 transect length fields are missing.');
assert(all(ismember({'ScanIndex','Date'}, S.Properties.VariableNames)), ...
    'A1 scan date fields are missing.');

% Sort dates without relying on current input-table row order.
[dateSorted, order] = sort(S.Date);
scanIDs = S.ScanIndex(order);
assert(numel(unique(scanIDs)) == numel(scanIDs), 'Duplicate scan indices.');
if isdatetime(dateSorted)
    xdate = dateSorted;
else
    xdate = datetime(dateSorted,'ConvertFrom','datenum');
end
nScan = numel(scanIDs);
labels = {'All sails (>=0.6 m)', 'Below 1 m (0.6-1 m)', 'At least 1 m (>=1 m)'};
nClass = numel(labels);
Spacing_m = nan(nScan,nClass);
Height_m = nan(nScan,nClass);
WidthOriginal_m = nan(nScan,nClass);
WidthCorrected_m = nan(nScan,nClass);
NAll = zeros(nScan,nClass);
NWidthQC = zeros(nScan,nClass);
Length_km = nan(nScan,1);

H = double(C.Height_m);
Wold = double(C.WidthFixed_m);
Wnew = double(C.WidthMin_m);
% A1 acceptance requires a valid original width and sail height >= 0.6 m.
accepted = isfinite(H) & H>=0.6 & isfinite(Wold) & Wold>0;
qc = accepted & logical(C.QCPass) & isfinite(Wnew) & Wnew>0;

for i = 1:nScan
    sid = scanIDs(i);
    len = double(D.TransectLength_km(D.ScanIndex==sid));
    assert(~isempty(len) && all(isfinite(len)) && all(len>=0), ...
        'Missing/invalid transect lengths for scan %d.', sid);
    Length_km(i) = sum(len);
    assert(Length_km(i)>0, 'Zero valid transect length, scan %d.', sid);
    onScan = C.ScanIndex == sid;
    for j = 1:nClass
        switch j
            case 1
                inClass = H>=0.6;
            case 2
                inClass = H>=0.6 & H<1;
            case 3
                inClass = H>=1;
        end
        allIdx = onScan & inClass & accepted;
        widthIdx = onScan & inClass & qc;
        NAll(i,j) = nnz(allIdx);
        NWidthQC(i,j) = nnz(widthIdx);
        if NAll(i,j)>0
            Spacing_m(i,j) = 1000*Length_km(i)/NAll(i,j);
            Height_m(i,j) = mean(H(allIdx));
        end
        if NWidthQC(i,j)>0
            WidthOriginal_m(i,j) = mean(Wold(widthIdx));
            WidthCorrected_m(i,j) = mean(Wnew(widthIdx));
        end
    end
end

% Tidy summary, available as output for diagnostics (not written to disk).
row = 0;
Stats = table('Size',[nScan*nClass,10], ...
    'VariableTypes',{'datetime','double','string','double','double', ...
                     'double','double','double','double','double'}, ...
    'VariableNames',{'Date','ScanIndex','HeightClass','NAll','NWidthQC', ...
                     'CharacteristicSpacing_m','MeanHeight_m', ...
                     'MeanWidthOriginal_m','MeanWidthCorrected_m','WidthReduction_pct'});
for i=1:nScan
    for j=1:nClass
        row = row+1;
        Stats.Date(row) = xdate(i);
        Stats.ScanIndex(row) = double(scanIDs(i));
        Stats.HeightClass(row) = string(labels{j});
        Stats.NAll(row) = NAll(i,j);
        Stats.NWidthQC(row) = NWidthQC(i,j);
        Stats.CharacteristicSpacing_m(row) = Spacing_m(i,j);
        Stats.MeanHeight_m(row) = Height_m(i,j);
        Stats.MeanWidthOriginal_m(row) = WidthOriginal_m(i,j);
        Stats.MeanWidthCorrected_m(row) = WidthCorrected_m(i,j);
        Stats.WidthReduction_pct(row) = 100*(1-WidthCorrected_m(i,j)/WidthOriginal_m(i,j));
    end
end

figure('Color','w','Name','Regional sail morphology by height', ...
    'Units','centimeters','Position',[2 2 27 17]);
t = tiledlayout(3,3,'TileSpacing','compact','Padding','compact');
for j=1:nClass
    ax = nexttile(t,j);
    plot(ax,xdate,Spacing_m(:,j),'-o','LineWidth',1.3,'MarkerSize',4);
    ylabel(ax,'Spacing (m)'); title(ax,labels{j});
    formatAxis(ax,xdate);

    ax = nexttile(t,3+j);
    plot(ax,xdate,Height_m(:,j),'-o','LineWidth',1.3,'MarkerSize',4);
    ylabel(ax,'Mean sail height (m)');
    formatAxis(ax,xdate);

    ax = nexttile(t,6+j);
    plot(ax,xdate,WidthOriginal_m(:,j),'-o','LineWidth',1.2, ...
        'MarkerSize',4,'DisplayName','Original width'); hold(ax,'on');
    plot(ax,xdate,WidthCorrected_m(:,j),'-s','LineWidth',1.2, ...
        'MarkerSize',4,'DisplayName','Corrected minimum width');
    ylabel(ax,'Mean sail width (m)');
    formatAxis(ax,xdate);
    if j==3, legend(ax,'Location','best','Box','off'); end
end
title(t,'Regional sail morphology (all FYI + SYI crossings)');
xlabel(t,'Survey date');
fprintf('\nRegional sail diagnostic: %d surveys; heights >=0.6 m.\n',nScan);
fprintf('Spacing = full valid transect length / class-specific crossing count.\n');
fprintf('Widths compared on same width-QC sample; no files saved.\n');
fprintf('\nOrientation correction: pooled mean sail-width reduction\n');
fprintf('  (All accepted width-QC crossings from all surveys, pooled)\n');
for j = 1:nClass
    switch j
        case 1, inClass = H>=0.6;
        case 2, inClass = H>=0.6 & H<1;
        case 3, inClass = H>=1;
    end
    idx = qc & inClass;
    if ~any(idx)
        fprintf('  %-23s  no valid widths\n', labels{j});
        continue
    end
    oldMean = mean(Wold(idx));
    newMean = mean(Wnew(idx));
    reduction = 100*(1-newMean/oldMean);
    fprintf('  %-23s  %7.3f -> %7.3f m  | reduction %5.2f%%  | N = %d\n', ...
        labels{j}, oldMean, newMean, reduction, nnz(idx));
end
fprintf('Percent reduction per survey is also available in Stats.WidthReduction_pct.\n');
end

function formatAxis(ax,dt)
    ax.Box = 'off';
    ax.XGrid = 'off'; ax.YGrid = 'off';
    if ~isempty(dt)
        xlim(ax,[min(dt)-days(6) max(dt)+days(6)]);
    end
    xtickformat(ax,'MMM');
end
