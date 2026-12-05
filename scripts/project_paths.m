function P = project_paths()
% Repository directories and source ALS data location.
P.root = fileparts(fileparts(mfilename('fullpath')));
P.inputs = fullfile(P.root, 'inputs');
P.processed = fullfile(P.root, 'processed');
P.figures = fullfile(P.root, 'figures');

% First choice: original NetCDF surveys within the repository.
P.als_local = fullfile(P.root, 'data', 'als');

% Alternative: edit this location if ALS NetCDF files are stored elsewhere.
P.als_external = fullfile(getenv('USERPROFILE'), 'Documents', 'MATLAB', 'datasets', 'als');

% Use the external location only when no NetCDF files are present locally.
if isfolder(P.als_local) && ~isempty(dir(fullfile(P.als_local, '*.nc')))
    P.als = P.als_local;
else
    P.als = P.als_external;
end
end
