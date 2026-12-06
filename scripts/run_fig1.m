function run_fig1(rebuildProcessed,plotFigure)
% Generate Figure 2: MOSAiC environmental conditions.
% Usage:
%   run_fig1          % Reuse available processed data
%   run_fig1(true)    % Rebuild processed data
%
% Existing ALS grids and QC masks are used as inputs.
% Output: figures/Fig2_forcing.png.

if nargin < 1
    rebuildProcessed = false;
end
if nargin < 2, plotFigure = true; end
validateattributes(plotFigure,{'logical','numeric'},{'scalar'});
validateattributes(rebuildProcessed,{'logical','numeric'},{'scalar'}, ...
    mfilename,'rebuildProcessed');
rebuildProcessed = logical(rebuildProcessed);

scriptDir = fileparts(mfilename('fullpath'));
rootDir = fileparts(scriptDir);
processedDir = fullfile(rootDir,'processed');
figureDir = fullfile(rootDir,'figures');
if ~isfolder(processedDir), mkdir(processedDir); end
if ~isfolder(figureDir), mkdir(figureDir); end

% Each row lists ALL outputs that must exist to skip a processing stage.
% These names are taken from the existing b01-b09 scripts.
steps = { ...
    'b01_mosaic_trajectory', { ...
        'MOSAiC_GPS_P158_I3_20190930_20200531.csv', ...
        'MOSAiC_GPS_NSIDCback_P158_I3_20190801_20200531.csv'}; ...
    'b02_carra2_precipitation', { ...
        'A8_CARRA2_MOSAiC_daily_precipitation.mat'}; ...
    'b03_imb_processing', { ...
        'A12_CARRA2_MOSAiC_daily_processed.mat', ...
        'A13_MERRA2_SMLG_5x5_raw_processed.mat', ...
        'A13_IMB_snow_ice_processed.mat'}; ...
    'b04_snow_depth', { ...
        'A53_snow_depth_for_environmental_figure.mat'}; ...
    'b05_cryosat2', { ...
        'A51_CS2_MOSAiC_129km_processed.mat'}; ...
    'b06_air_temperature', { ...
        'A52_Polarstern_air_temperature_legs1_3_processed.mat', ...
        'A56_CARRA2_Polarstern_temperature_2019_2020.mat'}; ...
    'b07_icesat2', { ...
        fullfile('IS2','ATL20_MOSAiC_daily_radius_sensitivity.mat'), ...
        fullfile('IS2','ATL20_MOSAiC_daily_radius_sensitivity.csv')}; ...
    'b08_als_freeboard', { ...
        'A57_ALS_regional_freeboard_masked.mat'} ...
    };

fprintf('\nFIGURE 2 REPRODUCTION\n');
fprintf('Repository: %s\n',rootDir);
fprintf('Rebuild processed outputs: %d\n',rebuildProcessed);

% A b-script can contain 'clear', so run it in its own function workspace.
% Add scripts/ for the two b-stages that are functions rather than scripts.
oldPath = path;
cleanupPath = onCleanup(@() path(oldPath));
addpath(scriptDir);

nRun = 0;
for k = 1:size(steps,1)
    stepName = steps{k,1};
    outputs = steps{k,2};
    scriptFile = fullfile(scriptDir,[stepName '.m']);

    missing = cell(0,1);
    for j = 1:numel(outputs)
        outputPath = fullfile(processedDir,outputs{j});
        if ~fileIsNonempty(outputPath)
            missing{end+1,1} = outputs{j}; %#ok<AGROW>
        end
    end

    % Check compatibility with the updated monthly KuLa processing.
if strcmp(stepName,'b04_snow_depth') && isempty(missing)
    try
        K = load(fullfile(processedDir,outputs{1}),'SnowFig');
        if ~isfield(K,'SnowFig') || ...
                ~all(isfield(K.SnowFig, ...
                {'kulaMonthlyDates','kulaMonthlyCm','kulaSource'}))
            missing = outputs(:);
        end
    catch
        missing = outputs(:);
    end
end

    if ~rebuildProcessed && isempty(missing)
        fprintf('[SKIP %d/%d] %s: all outputs exist\n', ...
            k,size(steps,1),stepName);
        continue;
    end

    if rebuildProcessed
        fprintf('\n[REBUILD %d/%d] %s\n',k,size(steps,1),stepName);
    else
        fprintf('\n[BUILD %d/%d] %s: missing output(s):\n', ...
            k,size(steps,1),stepName);
        for j = 1:numel(missing)
            fprintf('    processed/%s\n',missing{j});
        end
    end

    assert(isfile(scriptFile),'Missing MATLAB processing script: %s',scriptFile);
    tStart = tic;
    runOne(scriptFile,stepName);
    nRun = nRun + 1;

    % Some scripts catch errors without failing the caller. Verify results.
    for j = 1:numel(outputs)
        outputPath = fullfile(processedDir,outputs{j});
        assert(fileIsNonempty(outputPath), ...
            'Fig1:MissingProcessedOutput', ...
            'Step %s finished but its output is missing/empty: %s', ...
            stepName,outputPath);
    end
    fprintf('[OK] %s (%.1f s)\n',stepName,toc(tStart));
end

% When invoked solely for A-series prerequisites, defer Figure 2 to run_all.
if ~plotFigure
    fprintf('Environmental cache preparation complete. Figure 2 deferred.\n');
    return
end
% Always redraw Figure 2 for the normal standalone invocation.
plotName = 'b09_Fig1_forcing';
plotScript = fullfile(scriptDir,[plotName '.m']);
assert(isfile(plotScript),'Missing figure script: %s',plotScript);
fprintf('\n[PLOT] %s\n',plotName);
tStart = tic;
runOne(plotScript,plotName);
figFile = fullfile(figureDir,'Fig2_forcing.png');
assert(fileIsNonempty(figFile),'Fig1:MissingFigure', ...
    'Figure script completed but expected PNG is missing/empty: %s',figFile);
fprintf('[OK] Figure regenerated (%.1f s)\n',toc(tStart));
fprintf('\nSUCCESS: %d processed stage(s) run, %d reused; Figure 2: %s\n', ...
    nRun,size(steps,1)-nRun,figFile);
end

function runOne(filepath,name)
% Separate function scope: scripts using 'clear' cannot clear runner variables.
if ismember(name,{'b01_mosaic_trajectory','b06_air_temperature'})
    feval(name);
else
    run(filepath);
end
end

function tf = fileIsNonempty(filename)
info = dir(filename);
tf = isfile(filename) && isscalar(info) && info.bytes > 0;
end
