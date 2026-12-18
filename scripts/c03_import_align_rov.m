function c03_import_align_rov()
% Reconstruct ROV 0.5 m grids and R1 rotated grids from nine original .tab files.
% Based on keel_fr.m: original tdfread -> griddata -> rotation -> griddata.
root=fileparts(fileparts(mfilename('fullpath')));
rawDir=fullfile(root,'data','rov');
outDir=fullfile(root,'processed');
if ~isfolder(outDir), mkdir(outDir); end
names={ ...
 'PS122_2_18_19_20191231_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_19_27_20200107_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_20_23_20200114_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_21_36_20200121_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_22_45_20200128_ROV_MULTIBEAM_v1_new.tab'; ...
 % 'PS122_2_22_45_20200128_ROV_MULTIBEAM_v1_HR_new.tab'; ... duplicate date
 'PS122_2_23_29_20200204_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_24_70_20200211_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_2_25_44_20200218_ROV_MULTIBEAM_v1_new.tab'; ...
 'PS122_3_29_14_20200225_ROV_MULTIBEAM_v2_HR_new.tab'};
for i=1:numel(names)
 if ~isfile(fullfile(rawDir,names{i})), error('Missing ROV raw survey %d: %s',i,fullfile(rawDir,names{i})); end
end
xv_rov=-350:0.5:350; yv_rov=-350:0.5:350;
x_rov_reg=-100:0.5:100; y_rov_reg=-80:0.5:20;
[XX,YY]=meshgrid(xv_rov,yv_rov);
[XXX,YYY]=meshgrid(x_rov_reg,y_rov_reg);
d_fr_reg=nan(numel(y_rov_reg),numel(x_rov_reg),numel(names));
% Original ROV registration settings from keel_fr.m, not inferred from historical MAT.
x1=-88.5; y1=122; x2=-172; y2=139;
theta=90-atand((y2-y1)/(x2-x1));
R=[cosd(theta) -sind(theta); sind(theta) cosd(theta)];
[Xq,Yq]=meshgrid(xv_rov-x1,yv_rov-y1);
XY=[Xq(:) Yq(:)]*R';
Xqr=reshape(XY(:,1),size(Xq)); Yqr=reshape(XY(:,2),size(Yq));
manualX=zeros(1,numel(names)); manualX(1)=-3.5; manualX(7)=1.5;
for i=1:numel(names)
 fprintf('ROV %2d/%2d: reading %s\n',i,numel(names),names{i});
 D=tdfread(fullfile(rawDir,names{i}));
 x=D.Distance0x2C_realtive0x2C_X;
 y=D.Distance0x2C_relative0x2C_Y;
 z=D.Sea0x2Dice_draft_0x5Bm0x5D;
 if ischar(x) || ischar(y) || ischar(z), error('Non-numeric ROV values in %s',names{i}); end
 x=double(x); y=double(y); z=double(z);
 good=isfinite(x)&isfinite(y)&isfinite(z); x=x(good); y=y(good); z=z(good);
 if nnz(good)<3, error('No valid ROV XYZ data in %s',names{i}); end
 % Keep the two separate interpolation passes, as in the historical script.
 grid=griddata(x,y,z,XX,YY);
 d_fr_reg(:,:,i)=griddata(Xqr+manualX(i),Yqr,grid,XXX,YYY);
 fprintf('    raw points=%d, reconstructed pixels=%d\n',numel(x),nnz(isfinite(d_fr_reg(:,:,i))));
 clear grid D x y z
end
t_ROV=datetime({'31-Dec-2019','07-Jan-2020','14-Jan-2020','21-Jan-2020', ...
 '28-Jan-2020','04-Feb-2020','11-Feb-2020', ...
 '18-Feb-2020','25-Feb-2020'});
out=fullfile(outDir,'r1_rov_registered_rebuilt.mat');
save(out,'d_fr_reg','x_rov_reg','y_rov_reg','t_ROV','manualX','names','-v7.3');
fprintf('ROV registered grids saved: %s\n',out);
end
