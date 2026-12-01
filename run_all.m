function run_all()
%RUN_ALL Reproduce all manuscript figures.
%
% Run from any working directory.
% Existing launchers handle data checks and intermediate files.

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'scripts'),'-begin');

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

close all;
fprintf('\n=== All figure workflows completed ===\n');

end