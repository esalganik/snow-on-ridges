function run_figS4()
%RUN_FIGS4 Initial ridge-sail geometry and historical observations.
%
% Inputs:
%   processed/ridge_width_corrected.mat
%   inputs/StrubKlein_2012_appendix_paired_sails.csv
%
% Output:
%   figures/FigS4_initial_sail_geometry.png

scriptDir = fileparts(mfilename('fullpath'));
scriptFile = fullfile(scriptDir, ...
    'a22_plot_supplementary_figure_S4.m');

assert(isfile(scriptFile), ...
    'Missing Figure S4 plotting script: %s',scriptFile);

runIsolated(scriptFile);

end

function runIsolated(scriptFile)
run(scriptFile);
end