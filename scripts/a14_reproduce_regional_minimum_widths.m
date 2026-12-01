
% =========================================================
% A14 - REGIONAL RIDGE DETECTION AND MINIMUM-WIDTH ESTIMATION
%
% Stage 1: Detect regional ridge crossings using full-scan
%          modal freeboard and the regional QC masks.
% Stage 2: Estimate orientation-corrected minimum sail widths
%          and calculate regional ridge statistics.
%
% INPUTS:
%   processed/ALS_large_colocated/ALS_colocated_*.mat
%   processed/ALS_whole_scan_modal_freeboard.mat
%   processed/ridge_statistics/R*_statistics.mat
%
% Additional scientific inputs (copied once):
%   SYI_mask.mat
%   ALS_regional_QC_masks.mat
%
% OUTPUT:
%   processed/regional/
%       regional_ridge_statistics_40ridge_dates_v4_
%           masked_fullscan_mode.mat
%
%       regional_minimum_width_all_scans_
%           masked_fullscan_mode.mat
%
% =========================================================

clear;

% =========================================================
% PROJECT PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

scriptsDir = fullfile(projectDir,'scripts');

regionalDir = fullfile( ...
    projectDir,'processed','regional');

alsDir = fullfile( ...
    projectDir,'processed','ALS_large_colocated');

statsDir = fullfile( ...
    projectDir,'processed','ridge_statistics');

modesFile = fullfile( ...
    projectDir,'processed', ...
    'ALS_whole_scan_modal_freeboard.mat');

% =========================================================
% REPOSITORY PROCESSING IMPLEMENTATIONS
% =========================================================

coreA1 = fullfile( ...
    scriptsDir,'regional_masked_a1_core.m');

coreA11 = fullfile( ...
    scriptsDir,'regional_minimum_width_core.m');

% =========================================================
% EXPECTED OUTPUTS
% =========================================================

maskedA1File = fullfile( ...
    regionalDir, ...
    'regional_ridge_statistics_40ridge_dates_v4_masked_fullscan_mode.mat');

correctedFile = fullfile( ...
    regionalDir, ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

% =========================================================
% USER SETTINGS
% =========================================================

% Force the masked A1 calculation even when its existing
% reproducibility output is compatible.
forceMaskedA1 = false;

% Run masked A1 before the minimum-width calculation.
% Keep true on the first run.
runMaskedA1 = true;

% Compare outputs with original CO products.
compareOriginal = false;

% =========================================================
% VERIFY REPRODUCED INPUTS
% =========================================================

fprintf('\n====================================================\n');
fprintf('A14 - REGIONAL MINIMUM-WIDTH REPRODUCTION\n');
fprintf('====================================================\n');

assert(isfolder(alsDir), ...
    'Reproduced A03 ALS grids missing.');

assert(isfolder(statsDir), ...
    'Reproduced A06 ridge statistics missing.');

assert(isfile(modesFile), ...
    'Reproduced A01 whole-scan modes missing.');

alsFiles = dir(fullfile( ...
    alsDir,'ALS_colocated_*.mat'));

ridgeFiles = dir(fullfile( ...
    statsDir,'R*_statistics.mat'));

assert(numel(alsFiles)==15, ...
    'Expected 15 colocated ALS grids.');

assert(numel(ridgeFiles)==43, ...
    'Expected 43 ridge statistics files.');

if ~isfolder(scriptsDir)
    mkdir(scriptsDir);
end

if ~isfolder(regionalDir)
    mkdir(regionalDir);
end

% =========================================================
% FIXED SCIENTIFIC INPUTS (NO COPIES FROM OLD PROJECTS)
% =========================================================

assert(isfile(fullfile(projectDir,'inputs','SYI_mask.mat')), ...
    'Missing supplied input: inputs/SYI_mask.mat');
assert(isfile(fullfile(projectDir,'inputs','ALS_regional_QC_masks.mat')), ...
    'Missing supplied input: inputs/ALS_regional_QC_masks.mat');

% =========================================================
% USE VERSIONED LOCAL CORES ONLY; NEVER IMPORT EXTERNAL SCRIPTS
% =========================================================

assert(isfile(coreA1), 'Required local core missing: %s', coreA1);
assert(isfile(coreA11), 'Required local core missing: %s', coreA11);

% =========================================================
% VERIFY INPUTS AND LOCAL IMPLEMENTATIONS
% =========================================================

assert(isfile(coreA1), ...
    'Reproduced masked A1 implementation missing.');

assert(isfile(coreA11), ...
    'Reproduced masked A11 implementation missing.');

assert(isfile(fullfile( ...
    projectDir,'inputs','SYI_mask.mat')), ...
    'SYI polygon mask missing.');

assert(isfile(fullfile( ...
    projectDir,'inputs','ALS_regional_QC_masks.mat')), ...
    'Regional QC polygon mask missing.');

fprintf('\n====================================================\n');
fprintf('REPRODUCIBILITY INPUTS\n');
fprintf('====================================================\n');

fprintf('ALS surveys:       %d\n',numel(alsFiles));
fprintf('Tracked ridges:    %d\n',numel(ridgeFiles));

fprintf('Regional output:\n%s\n',regionalDir);

% =========================================================
% STAGE 1 - RUN MASKED A1
%
% Local A1 core uses paths relative to its own script location.
% =========================================================

if runMaskedA1

    fprintf('\nExecuting reproduced MASKED A1...\n');

    run(coreA1);

else

    assert(isfile(maskedA1File), ...
        'Masked A1 output missing.');

end

% =========================================================
% STAGE 2 - RUN MASKED A11
%
% The original implementation performs:
%
% - FYI/SYI polygon classification
% - full-scan modal threshold provenance checks
% - A13 QC-mask consistency verification
% - 12-direction crest-connected width calculation
% - original crossing reproduction QC
% - valid-length subdivision by SYI polygon
% - regional and height-class statistics
% - output saving
% =========================================================

fprintf('\nExecuting reproduced MASKED A11...\n');

run(coreA11);

% The original A11 implementation saves:
%
% regional_minimum_width_all_scans_masked_fullscan_mode.mat
%
% and:
%
% regional_minimum_width_seasonal_masked_fullscan_mode.png
%
% inside processed/regional/.
