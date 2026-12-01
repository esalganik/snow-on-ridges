function c01_import_als()
% Recreates the twelve rotated ALS grids from the original sail_keel.m.
% Original sail_data.mat is never changed.
root = fileparts(fileparts(mfilename('fullpath')));
rawDir = fullfile(root,'data','als');
% Existing central ALS archive is an optional fallback to avoid duplicating large files.
if ~isfolder(rawDir) || isempty(dir(fullfile(rawDir,'*.nc')))
    rawDir = fullfile(fileparts(root),'datasets','als');
end
outFile = fullfile(root,'processed','r1_als_rebuilt.mat');
scanSpec = {
    'fb_11_12', 'awi-mosaic-l4-als-vq580-stere-0p50m-20191112T102816-20191112T105946-fv2p0.nc', [-355.267, -271.795, -406.27, -321.8], -0.68;
    'fb_11_19', 'awi-mosaic-l4-als-vq580-stere-0p50m-20191119T040215-20191119T045746-fv2p0.nc', [-362.926, -260.086, -415.427, -311.089], -0.33;
    'fb_11_30', 'awi-mosaic-l4-als-vq580-stere-0p50m-20191130T045020-20191130T053034-fv2p0.nc', [-362.414, -257.611, -413.417, -307.621], 0;
    'fb_12_24', 'awi-mosaic-l4-als-vq580-stere-0p50m-20191224T074016-20191224T091619-fv2p0.nc', [-365.663, -253.866, -416.166, -304.367], 0;
    'fb_12_25', 'awi-mosaic-l4-als-vq580-stere-0p50m-20191225T140809-20191225T154011-fv2p0.nc', [-366.273, -256.274, -416.775, -306.775], 0;
    'fb_01_16', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200116T063418-20200116T075650-fv2p0.nc', [-366.765, -260.262, -417.268, -310.764], 0;
    'fb_01_21', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200121T103600-20200121T122819-fv2p0.nc', [-365.314, -259.354, -416.316, -309.855], 0;
    'fb_01_28', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200128T063509-20200128T080711-fv2p0.nc', [-365.315, -260.717, -416.819, -310.218], 0;
    'fb_02_04', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200204T071527-20200204T091021-fv2p0.nc', [-367.73, -255.722, -419.733, -306.225], 0;
    'fb_02_12', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200212T085139-20200212T103142-fv2p0.nc', [-368.303, -259.344, -419.305, -309.345], 0;
    'fb_02_17', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200217T090040-20200217T104943-fv2p0.nc', [-365.741, -259.756, -417.744, -309.759], 0;
    'fb_02_27', 'awi-mosaic-l4-als-vq580-stere-0p50m-20200227T115053-20200227T125254-fv2p0.nc', [-367.211, -256.844, -419.213, -305.847], 0;
};
x_reg = -45:0.5:45;
y_reg = -80:0.5:20;
[XX,YY] = meshgrid(x_reg,y_reg);
rebuilt = struct();
for i = 1:size(scanSpec,1)
    key = scanSpec{i,1}; filename = scanSpec{i,2}; xy = scanSpec{i,3}; offset = scanSpec{i,4};
    src = fullfile(rawDir,filename);
    if ~isfile(src), error('Missing raw ALS file (%d/12): %s',i,src); end
    % Legacy scripts use freeboard_estimate for all 12 selected dates.
    z = ncread(src,'freeboard_estimate');
    xc = ncread(src,'xc'); yc = ncread(src,'yc');
    x1=xy(1); y1=xy(2); x2=xy(3); y2=xy(4);
    [~,ix0]=min(abs(xc-(x2-50))); [~,ix1]=min(abs(xc-(x1+50)));
    [~,iy0]=min(abs(yc-(y2-50))); [~,iy1]=min(abs(yc-(y1+50)));
    xv=xc(ix0:ix1)-x1; yv=yc(iy0:iy1)-y1;
    subset=z(ix0:ix1,iy0:iy1);
    theta=90-atand((y2-y1)/(x2-x1));
    R=[cosd(theta) -sind(theta); sind(theta) cosd(theta)];
    [Xq,Yq]=meshgrid(xv,yv);
    rotated=[Xq(:),Yq(:)]*R';
    Xqr=reshape(rotated(:,1),size(Xq));
    Yqr=reshape(rotated(:,2),size(Yq));
    % Legacy griddata default is linear; keep the same call.
    fb_reg=griddata(Xqr,Yqr,subset',XX,YY);
    rebuilt.(key)=fb_reg+offset;
    fprintf('Imported %2d/12: %s  finite=%d\n',i,key,nnz(isfinite(fb_reg)));
end
if ~isfolder(fileparts(outFile)), mkdir(fileparts(outFile)); end
save(outFile,'rebuilt','x_reg','y_reg','scanSpec','-v7.3');
fprintf('Saved: %s\n',outFile);
end
