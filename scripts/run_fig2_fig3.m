function run_fig2_fig3(mode)
% Generate Figures 3 and 4: R1 evolution and Magnaprobe validation.
% All generated data stay under processed/, figures under figures/.
% Usage:
%   run_fig2_fig3             generate both figures; process missing inputs
%   run_fig2_fig3('fig2')     Figure 3 only (R1 evolution)
%   run_fig2_fig3('fig3')     Figure 4 only (Magnaprobe validation)
%   run_fig2_fig3('rebuild')  force all data-processing stages
%
if nargin < 1 || isempty(mode), mode='all'; end
mode = lower(char(mode));
if ~ismember(mode,{'all','fig2','fig3','figures','rebuild'})
    error('Mode must be all, fig2, fig3, figures, or rebuild.');
end
root = fileparts(fileparts(mfilename('fullpath')));
scriptsDir = fullfile(root,'scripts');
assert(isfolder(scriptsDir),'Missing scripts folder: %s',scriptsDir);
addpath(scriptsDir);
rehash toolboxcache;

outDir = fullfile(root,'processed');
figDir = fullfile(root,'figures');
if ~isfolder(outDir), mkdir(outDir); end
if ~isfolder(figDir), mkdir(figDir); end

fig2 = ismember(mode,{'all','fig2','figures','rebuild'});
fig3 = ismember(mode,{'all','fig3','figures','rebuild'});
force = strcmp(mode,'rebuild');

if fig2, maps={'oslo','broc','managua100'}; else, maps={}; end
if fig3, maps=[maps, {'nuuk'}]; end
for i=1:numel(maps)
    file=fullfile(root,'inputs',[maps{i},'.mat']);
    assert(isfile(file),'Missing colormap: %s',file);
    v=whos('-file',file);
    assert(any(strcmp({v.name},maps{i})), ...
        'Colormap file %s must contain variable %s.',file,maps{i});
end

als1=fullfile(outDir,'r1_als_rebuilt.mat');
als2=fullfile(outDir,'r1_als_aligned_rebuilt.mat');
rov=fullfile(outDir,'r1_rov_registered_rebuilt.mat');
keel=fullfile(outDir,'r1_keel_metrics.mat');

fprintf('\n=== C: R1 Figures 3 and 4 ===\n');
if force || ~isfile(als2)
    if force || ~isfile(als1)
        fprintf('[BUILD] Import ALS\n');
        c01_import_als();
        assert(isfile(als1),'ALS importer produced no output: %s',als1);
    else
        fprintf('[REUSE] ALS grid stack\n');
    end
    fprintf('[BUILD] Align ALS\n');
    c02_align_als();
    assert(isfile(als2),'ALS alignment produced no output: %s',als2);
else
    fprintf('[REUSE] Aligned ALS data\n');
end

rovRebuilt = force || ~isfile(rov);
if rovRebuilt
    fprintf('[BUILD] Import and register ROV\n');
    c03_import_align_rov();
    assert(isfile(rov),'ROV registration produced no output: %s',rov);
else
    fprintf('[REUSE] Registered ROV data\n');
end

if fig2
    if force || rovRebuilt || ~isfile(keel)
        fprintf('[BUILD] Calculate keel metrics\n');
        c04_keel_metrics();
        assert(isfile(keel),'Keel metrics produced no output: %s',keel);
    else
        fprintf('[REUSE] Keel metrics\n');
    end
    fprintf('\n=== Generate Figure 3 ===\n');
    rehash toolboxcache;
    c05_figure2();
end
if fig3
    fprintf('\n=== Generate Figure 4 ===\n');
    rehash toolboxcache;
    c06_figure3();
end
fprintf('\n=== Completed R1: %s ===\n',mode);
end
