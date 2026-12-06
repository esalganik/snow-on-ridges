function run_all()
%RUN_ALL Reproduce all manuscript figures.
%
% Run from any working directory.
% Existing launchers handle data checks and intermediate files.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'scripts'),'-begin');
check_serial_setup();
tAll=tic;

fprintf('\n=== Figures 1, 5-7, S1 and S2 ===\n');
run_all_figures_4_6_s1_s3();

fprintf('\n=== Figure 2 ===\n');
run_fig1();

fprintf('\n=== Supplementary Figure S4 ===\n');
run_figS4();

fprintf('\n=== Figures 3 and 4 ===\n');
run_fig2_fig3();

fprintf('\n=== Allie''s Ridge validation ===\n');
run_figS3();

fprintf('\n=== Figure 8: UMD-RDA upscaling ===\n');
run_fig8();

% Check only the manuscript PNG outputs; optional diagnostics are not run.
expected = {'Fig1_map.png','Fig2_forcing.png','Fig3_R1.png', ...
    'Fig4_Validation.png','Fig5_43_ridges.png','Fig6_regional.png', ...
    'Fig7_snow_budget.png','Fig8_UMD-RDA.png','FigS1_window.png', ...
    'FigS2_predictors.png','FigS3_AR_transect.png','FigS4_initial_sail_geometry.png'};
for k=1:numel(expected)
    f=fullfile(root,'figures',expected{k});
    d=dir(f);
    assert(isfile(f) && isscalar(d) && d.bytes>0,'Missing manuscript figure: %s',f);
end
fprintf('All 12 manuscript PNG files present.\n');
close all;
fprintf('\n=== All figure workflows completed in %.2f min ===\n',toc(tAll)/60);

end