
%% Diagnostic: sensitivity of reconstructed ridge snow depth
% and regional snow-volume partition.
%
% Standalone script. No files are loaded, saved, or modified.
% Uses previously reported MOSAiC May 2020 estimates.
%
% Tests:
% 1. Cohort-weighted vs fixed-November initial snow
% 2. Alternative initial ridge snow-depth offsets
% 3. Alternative nominal ridge-neighborhood area fractions
%
% Important:
% The alternative area fractions are hypothetical sensitivity
% scenarios, NOT validated overlap corrections.

%% 1. Published / processed baseline values

S_ridge = 18.66;       % cm, predicted May ridge accumulation
h0_cohort = 13.59;     % cm, cohort-weighted initial snow
h0_nov = 12.36;        % cm, fixed 12 November IMB snow
h_nonridge = 17.0;     % cm, approximate May non-ridge depth

f_baseline = 0.24;     % nominal ridge-neighborhood area fraction

%% 2. Initial snow assumptions

initialNames = {
    'Fixed November'
    'Cohort weighted'
    'Cohort -5 cm'
    'Cohort +5 cm'
};

initialSnow = [
    h0_nov
    h0_cohort
    h0_cohort - 5
    h0_cohort + 5
];

%% 3. Coverage sensitivity

% 24% is the reported nominal coverage.
% 21% and 18% are hypothetical lower-coverage scenarios.
%
% The measured 10.9% overlap along detection transects
% is NOT applied directly as a two-dimensional correction.

f_values = [0.18, 0.21, 0.24];

%% 4. Calculate sensitivity matrix

nInitial = numel(initialSnow);
nCoverage = numel(f_values);

ridgeDepth = S_ridge + initialSnow;

depthRatio = ridgeDepth ./ h_nonridge;

snowVolumeFraction = nan(nInitial, nCoverage);
regionalSnowDepth = nan(nInitial, nCoverage);
nonridgeDeficit = nan(nInitial, nCoverage);

for i = 1:nInitial
    for j = 1:nCoverage

        f = f_values(j);
        hr = ridgeDepth(i);
        hn = h_nonridge;

        hRegional = f * hr + (1-f) * hn;

        snowVolumeFraction(i,j) = ...
            (f * hr) / hRegional;

        regionalSnowDepth(i,j) = hRegional;

        nonridgeDeficit(i,j) = ...
            100 * (1 - hn / hRegional);
    end
end

%% 5. Console results

fprintf('\n');
fprintf('============================================\n');
fprintf('FIGURE A4 SENSITIVITY DIAGNOSTIC\n');
fprintf('============================================\n');

fprintf('\nInitial-snow assumptions:\n');

for i = 1:nInitial
    fprintf('%-18s  h0=%6.2f cm  ', ...
        initialNames{i}, initialSnow(i));

    fprintf('ridge=%6.2f cm  ratio=%5.2f\n', ...
        ridgeDepth(i), depthRatio(i));
end

fprintf('\nArea-coverage scenarios:\n');

for j = 1:nCoverage
    fprintf('\nNominal coverage: %.0f%%\n', ...
        100*f_values(j));

    for i = 1:nInitial

        fprintf(['  %-18s volume=%5.1f%%  ' ...
                 'regional=%5.2f cm  ' ...
                 'non-ridge deficit=%5.1f%%\n'], ...
            initialNames{i}, ...
            100*snowVolumeFraction(i,j), ...
            regionalSnowDepth(i,j), ...
            nonridgeDeficit(i,j));
    end
end

%% 6. Baseline versus fixed-November comparison

iCohort = 2;
iFixed = 1;
jBaseline = find(abs(f_values-f_baseline)<1e-10,1);

fprintf('\n============================================\n');
fprintf('BASELINE COMPARISON (24%% COVERAGE)\n');
fprintf('============================================\n');

fprintf('Cohort ridge depth: %.2f cm\n', ...
    ridgeDepth(iCohort));

fprintf('Fixed-Nov ridge depth: %.2f cm\n', ...
    ridgeDepth(iFixed));

fprintf('Difference: %.2f cm\n', ...
    ridgeDepth(iCohort)-ridgeDepth(iFixed));

fprintf('Cohort depth ratio: %.3f\n', ...
    depthRatio(iCohort));

fprintf('Fixed-Nov depth ratio: %.3f\n', ...
    depthRatio(iFixed));

fprintf('Cohort snow-volume fraction: %.2f%%\n', ...
    100*snowVolumeFraction(iCohort,jBaseline));

fprintf('Fixed-Nov snow-volume fraction: %.2f%%\n', ...
    100*snowVolumeFraction(iFixed,jBaseline));

%% 7. Visualization: no saving

figure('Color','w','Name','Figure A4 sensitivity');

tiledlayout(1,2,'TileSpacing','compact');

% Panel A: Ridge / non-ridge snow-depth ratio

nexttile;

bar(depthRatio);
yline(2,'--','Ratio = 2');

set(gca,'XTick',1:nInitial, ...
    'XTickLabel',initialNames);

xtickangle(30);
ylabel('Ridge / non-ridge snow-depth ratio');
title('Initial snow sensitivity');
grid off;
box on;

% Panel B: Snow-volume fraction vs area coverage

nexttile;
hold on;

for i = 1:nInitial
    plot(100*f_values, ...
        100*snowVolumeFraction(i,:), ...
        '-o','LineWidth',1.5, ...
        'DisplayName',initialNames{i});
end

xline(100*f_baseline,'--', ...
    'Nominal coverage');

xlabel('Ridge-neighborhood area fraction (%)');
ylabel('Ridge-neighborhood snow-volume fraction (%)');
title('Area and initial snow sensitivity');

legend('Location','northwest');
grid off;
box on;

fprintf('\nDiagnostic finished. No files saved.\n');
