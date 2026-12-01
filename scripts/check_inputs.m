% Preflight for the clean repository; runs no ALS calculations.
clear;
root = fileparts(fileparts(mfilename('fullpath')));
inputDir = fullfile(root,'inputs');
files = {'ridge_manual_inputs.mat','ridge_analysis_regions.mat', ...
         'SYI_mask.mat','ALS_regional_QC_masks.mat'};
vars = {'Ridges','Regions','syi_x','Masks'};
fprintf('Repository: %s\n',root);
for k=1:numel(files)
    p = fullfile(inputDir,files{k});
    assert(isfile(p),'Missing fixed input: %s',p);
    info = whos('-file',p);
    assert(any(strcmp({info.name},vars{k})), ...
        'Expected variable %s missing from %s',vars{k},p);
    fprintf('OK: %s (%s)\n',files{k},vars{k});
end
A = load(fullfile(inputDir,files{1}),'Ridges');
B = load(fullfile(inputDir,files{2}),'Regions');
assert(numel(A.Ridges)==43,'Expected 43 manual ridge records');
assert(numel(B.Regions)==43,'Expected 43 analysis regions');
fprintf('OK: 43 ridge records in both supplied datasets.\n');
P = project_paths();
alsDir = P.als;
fprintf('ALS folder exists: %d (%s)\n',isfolder(alsDir),alsDir);
fprintf('Preflight complete; scientific results not validated.\n');
