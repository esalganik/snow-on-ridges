
function run_figS4()
%RUN_FIGS4 Reproduce supplementary Figure S4.
% Requires processed regional snow predictions and IMB snow data.
% Output: figures/FigS4.png

scriptDir = fileparts(mfilename('fullpath'));
scriptFile = fullfile(scriptDir, ...
    'plot_FigS4_snow_depth_partition.m');

assert(isfile(scriptFile), ...
    'Missing Figure S4 plotting script: %s',scriptFile);

runIsolated(scriptFile);

end

function runIsolated(scriptFile)
run(scriptFile);
end
