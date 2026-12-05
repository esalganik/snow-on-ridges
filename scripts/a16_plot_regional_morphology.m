
% =========================================================
% A16 - FIGURE 6: REGIONAL AND TRACKED RIDGE MORPHOLOGY
%
% PANELS:
% (a) FYI sail width evolution
% (b) FYI W/H evolution
% (c) Regional vs tracked FYI width-height geometry
% (d) Regional ridge density
% (e) FYI widening versus initial sail height
% (f) FYI W/H change rate by height class
%
% INPUTS:
%   A10: processed/ridge_width_corrected.mat
%   A14: processed/regional/
%        regional_minimum_width_all_scans_
%        masked_fullscan_mode.mat
%
% OPTIONAL:
%   A15 regional validation report
%
% OUTPUT:
%   figures/Fig6_regional.png
%
% =========================================================

clear;

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

% Repository directories
scriptsDir = fullfile(projectDir,'scripts');

regionalDir = fullfile( ...
    projectDir,'processed','regional');

figuresDir = fullfile(projectDir,'figures');

% Reproduced scientific inputs
trackedFile = fullfile( ...
    projectDir,'processed', ...
    'ridge_width_corrected.mat');

regionalFile = fullfile( ...
    regionalDir, ...
    'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

validationFile = fullfile( ...
    regionalDir,'validation', ...
    'regional_validation.mat');

% Imported figure implementation
coreScript = fullfile( ...
    scriptsDir,'regional_morphology_figure_core.m');

% Final figure
outputFile = fullfile( ...
    figuresDir,'Fig6_regional.png');

% =========================================================
% SETTINGS
% =========================================================

% The local Figure 6 plotting implementation is required.

% Require an existing A15 validation to have passed.
% Set to false to examine a figure before validation
% is finished.
requireValidationPass = false;

% =========================================================
% CREATE OUTPUT DIRECTORIES
% =========================================================

if ~isfolder(scriptsDir)
    mkdir(scriptsDir);
end

if ~isfolder(figuresDir)
    mkdir(figuresDir);
end

% =========================================================
% VERIFY SCIENTIFIC INPUTS
% =========================================================

fprintf('\n====================================================\n');
fprintf('A16 - GENERATE FIGURE 6\n');
fprintf('====================================================\n');

assert(isfile(trackedFile), ...
    'Missing A10 tracked-ridge dataset:\n%s', ...
    trackedFile);

assert(isfile(regionalFile), ...
    'Missing A14 regional dataset:\n%s', ...
    regionalFile);

T = load(trackedFile,'CorrectedObservations');

assert(isfield(T,'CorrectedObservations'), ...
    'A10 output lacks CorrectedObservations.');

assert(istable(T.CorrectedObservations), ...
    'CorrectedObservations is not a table.');

nTracked = height(T.CorrectedObservations);

assert(nTracked==385, ...
    'Expected 385 tracked observations, found %d.', ...
    nTracked);

requiredTracked = { ...
    'RidgeID','ScanIndex','DateNum', ...
    'W_min_m','WH_min','QCpass'};

assert(all(ismember( ...
    requiredTracked, ...
    T.CorrectedObservations.Properties.VariableNames)), ...
    'A10 tracked dataset lacks required variables.');

R = load(regionalFile, ...
    'CorrectedCrossings','RegionalSummary');

assert(isfield(R,'CorrectedCrossings') && ...
       isfield(R,'RegionalSummary'), ...
    'A14 output lacks regional crossings or summaries.');

assert(istable(R.CorrectedCrossings) && ...
       istable(R.RegionalSummary), ...
    'Regional A14 outputs must be tables.');

requiredRegional = { ...
    'ScanIndex','IceType', ...
    'Height_m','WidthMin_m', ...
    'WHMin','QCPass'};

assert(all(ismember( ...
    requiredRegional, ...
    R.CorrectedCrossings.Properties.VariableNames)), ...
    'A14 crossings lack required variables.');

requiredSummary = { ...
    'Date','ScanIndex','IceType', ...
    'NQC','ValidTransect_km'};

assert(all(ismember( ...
    requiredSummary, ...
    R.RegionalSummary.Properties.VariableNames)), ...
    'A14 regional summary lacks required variables.');

nRegional = height(R.CorrectedCrossings);
nQC = nnz(R.CorrectedCrossings.QCPass);

nScans = numel(unique(R.RegionalSummary.ScanIndex));

assert(nScans==15, ...
    'Expected 15 regional surveys, found %d.',nScans);

fprintf('Tracked observations:     %d\n',nTracked);
fprintf('Regional crossings:       %d\n',nRegional);
fprintf('Regional QC crossings:    %d\n',nQC);
fprintf('Regional surveys:         %d\n',nScans);

clear T R

% =========================================================
% CHECK A15 VALIDATION
% =========================================================

if isfile(validationFile)

    V = load(validationFile,'Validation');

    assert(isfield(V,'Validation') && ...
        isfield(V.Validation,'Status'), ...
        'Invalid A15 validation report.');

    validationStatus = string(V.Validation.Status);

    fprintf('A15 validation:          %s\n', ...
        validationStatus);

    if requireValidationPass

        assert(validationStatus=="PASS", ...
            ['A15 regional validation has not passed. ' ...
             'Inspect A15 before reproducing Figure 5.']);

    end

else

    if requireValidationPass

        error(['Run A15 first, or set ' ...
            'requireValidationPass=false for a preliminary figure.']);

    end

end

% =========================================================
% USE VERSIONED LOCAL FIGURE CORE ONLY
% =========================================================

assert(isfile(coreScript), 'Required local figure core missing: %s', coreScript);

% =========================================================
% VERIFY THAT THE LOCAL IMPLEMENTATION IS SELF-CONTAINED
% =========================================================

assert(isfile(coreScript), ...
    'Reproduced Figure 5 code missing.');

sourceCheck = fileread(coreScript);

assert(contains(sourceCheck, ...
    '''processed'',''ridge_width_corrected.mat'''), ...
    'Figure 5 input path was not adapted.');

assert(contains(sourceCheck, ...
    '''figures'',''Fig6_regional.png'''), ...
    'Figure 6 output path was not adapted.');

clear sourceCheck

% =========================================================
% EXECUTE FIGURE 6 PLOTTING SCRIPT
% =========================================================

% The original plotting script starts with clear/clc.
% This is intentional and does not affect the input files.
run(coreScript);

% Output: figures/Fig6_regional.png (300 dpi).
