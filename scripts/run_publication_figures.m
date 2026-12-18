function run_publication_figures(figureIDs)
%RUN_PUBLICATION_FIGURES Regenerate the 12 manuscript figures from existing data.
%   run_publication_figures                    % all figures
%   run_publication_figures({'Fig2','Fig6'})     % selected figures
%   run_publication_figures('FigS3')            % one figure
% No preprocessing/rebuild runners are called. Required inputs and caches must
% already exist. Figures 4 and 8 still read the original CSV / NetCDF inputs,
% and the plotting scripts retain their existing figure-specific calculations.
% Existing PNGs are overwritten in figures/. Figure S3 also retains its
% existing write of the scalar validation CSV under processed/.
scriptDir = fileparts(mfilename('fullpath'));
root = fileparts(scriptDir);
addpath(scriptDir,'-begin');
rehash;
if ~isfolder(fullfile(root,'figures')), mkdir(fullfile(root,'figures')); end
assert(isfolder(fullfile(root,'processed')), ...
    'Missing processed folder. Copy/link the original project data first.');
% ID, actual entry point, function flag, original output filename.
plots = {
    'Fig1','a19_plot_figure1_map',false,'Fig1_map.png';
    'Fig2','b09_Fig1_forcing',false,'Fig2_forcing.png';
    'Fig3','c05_figure2',true,'Fig3_R1.png';
    'Fig4','c06_figure3',true,'Fig4_Validation.png';
    'Fig5','a12_plot_snow_accumulation_model',false,'Fig5_43_ridges.png';
    'Fig6','a16_plot_regional_morphology',false,'Fig6_regional.png';
    'Fig7','a18_plot_regional_snow_budget',false,'Fig7_snow_budget.png';
    'Fig8','e03_plot_figure8',true,'Fig8_UMD-RDA.png';
    'FigS1','a20_plot_supplementary_figure_S1',false,'FigS1_window.png';
    'FigS2','a21_plot_supplementary_figure_S2',false,'FigS2_predictors.png';
    'FigS3','d03_plot_allies_validation',true,'FigS3_AR_transect.png';
    'FigS4','a22_plot_supplementary_figure_S4',false,'FigS4_initial_sail_geometry.png'};
if nargin < 1 || isempty(figureIDs)
    figureIDs = string(plots(:,1));
else
    figureIDs = string(figureIDs);
end
assert(all(ismember(figureIDs,string(plots(:,1)))), ...
    'Unknown figure ID. Use Fig1...Fig8 or FigS1...FigS4.');
start = tic;
for k = 1:size(plots,1)
    if ~ismember(string(plots{k,1}),figureIDs), continue; end
    id = plots{k,1};
    fprintf('\n>>> %s: %s\n',id,plots{k,2});
    one = tic;
    scriptFile = fullfile(scriptDir,[plots{k,2} '.m']);
    assert(isfile(scriptFile),'Missing figure generator: %s',scriptFile);
    if plots{k,3}
        feval(plots{k,2});
    else
        runIsolated(scriptFile);
    end
    out = fullfile(root,'figures',plots{k,4});
    assert(isfile(out),'Missing PNG: %s',out);
    info = imfinfo(out);
    fprintf('PNG dimensions: %d x %d pixels (%.2f in wide at 300 dpi)\n', ...
        info.Width,info.Height,info.Width/300);
    fprintf('<<< %s completed in %.1f s\n',id,toc(one));
end
fprintf('\nPublication figures completed in %.1f s.\n',toc(start));
end

function runIsolated(scriptFile)
% The original scripts contain clear; isolate them from the runner workspace.
run(scriptFile);
end
