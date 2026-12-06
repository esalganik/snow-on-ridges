function run_fig8()
%RUN_FIG8 Reproduce Figure 8: pan-Arctic UMD-RDA experimental upscaling.
% Cached processing is skipped when the corresponding MAT files exist.

P = project_paths();

% Generate the MOSAiC FWHM calibration if missing.
if ~isfile(fullfile(P.processed,'ridge_width_fwhm_corrected.mat')) || ~isfile(fullfile(P.processed,'snow_model_fwhm_results.mat'))
    run_all_figures_4_6_s1_s3();
end

e01_prepare_UMDRDA_geometry();
e02_prepare_UMDRDA_snow_context();
e03_plot_figure8();

end