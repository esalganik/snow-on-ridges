function c12_diagnostic_SYI_map_registration(alsDate)
% C12 - READ-ONLY: register published MOSAiC ice-type chart to ALS map.
% Uses MATLAB cpselect (Image Processing Toolbox) for reliable matched
% landmark selection. Does not save, rewrite, or modify any input files.
%
% Usage:
%   c12_diagnostic_SYI_map_registration
%   c12_diagnostic_SYI_map_registration('20200107')
%
% In CONTROL POINT SELECTION: choose matching landmarks in the published
% ice-type chart (moving image) and ALS preview (fixed image). Make at
% least 4 pairs, widely separated. Click 'File > Save Points to Workspace'
% is NOT necessary. Click 'File > Close Control Point Selection Tool' or
% close the tool when finished; cpselect(...,'Wait',true) returns the points.
% In some MATLAB versions use the tool's 'Accept' button when prompted.
% A preliminary image overlay is shown to CHECK the fitted geometry.

if nargin<1 || isempty(alsDate), alsDate='20191225'; end
if isnumeric(alsDate), alsDate=sprintf('%08d',alsDate); end
alsDate=char(alsDate);
assert(numel(alsDate)==8 && all(isstrprop(alsDate,'digit')), ...
    'ALS date must be an 8-character YYYYMMDD string.');
root=fileparts(fileparts(mfilename('fullpath')));
imageFile=fullfile(root,'data','tc-19-5111-2025-f02-web.png');
alsFile=fullfile(root,'processed','ALS_large_colocated', ...
    ['ALS_colocated_' alsDate '.mat']);
ridgeDir=fullfile(root,'processed','ridges');
statsDir=fullfile(root,'processed','ridge_statistics');
assert(isfile(imageFile),'Published figure not found: %s',imageFile);
assert(isfile(alsFile),'Colocated ALS file not found: %s',alsFile);
assert(exist('cpselect','file')==2 && exist('fitgeotrans','file')==2, ...
    'C12 requires cpselect and fitgeotrans from Image Processing Toolbox.');

% Classification is read DIRECTLY from the A09 analysis product.
% DO NOT use anchor index, height, or map color to assign age here.
ageFile=fullfile(root,'processed','ridge_snow_30m.mat');
assert(isfile(ageFile), ...
    'Missing A09 age classification: %s. Run a09_snow_response first.',ageFile);
Ages=load(ageFile,'SnowObservations');
assert(isfield(Ages,'SnowObservations'), ...
    'A09 file lacks SnowObservations.');
T=Ages.SnowObservations;
assert(istable(T) && ...
    all(ismember({'RidgeID','IceCode'},T.Properties.VariableNames)), ...
    'Unexpected A09 table layout.');

ids=(1:43)'; ageCode=nan(43,1); ridgeXY=nan(43,2);
anchorDate=datetime(alsDate,'InputFormat','yyyyMMdd');
anchorDifferenceDays=nan(43,1);
for r=1:43
    ic=unique(double(T.IceCode(double(T.RidgeID)==r)));
    assert(numel(ic)==1 && ismember(ic,[1 2]), ...
        'R%d age label is absent or inconsistent in A09.',r);
    ageCode(r)=ic;
    rf=fullfile(ridgeDir,sprintf('R%d_final_colocation.mat',r));
    assert(isfile(rf),'Missing registered ridge anchors: %s',rf);
    R=load(rf,'ridge_anchor_points','scan_times');
    valid=find(all(isfinite(R.ridge_anchor_points),2) & ...
        ~isnat(R.scan_times(:)));
    assert(~isempty(valid),'No registered anchor coordinates for R%d.',r);
    % Choose ridge's registered anchor closest to the displayed ALS date.
    [d,j]=min(abs(days(R.scan_times(valid)-anchorDate)));
    anchorDifferenceDays(r)=d;
    ridgeXY(r,:)=double(R.ridge_anchor_points(valid(j),:));
end
isSYI=ageCode==2; isFYI=ageCode==1;
fprintf('\n=== C12: A09 ICE-TYPE LABELS + PUBLISHED ICE CHART ===\n');
fprintf('ALS survey: %s | published SAR: 31 Dec 2019\n',alsDate);
fprintf('FYI (%d): %s\n',nnz(isFYI),mat2str(ids(isFYI)'));
fprintf('SYI (%d): %s\n',nnz(isSYI),mat2str(ids(isSYI)'));
assert(nnz(isSYI)==9 && nnz(isFYI)==34, ...
    'Expected 34 FYI and 9 SYI ridges in A09, found %d and %d.', ...
    nnz(isFYI),nnz(isSYI));
if max(anchorDifferenceDays)>30
    warning(['Some ridge locations use anchors more than 30 days from ' ...
        'the selected ALS scan. Review individual dates below.']);
end

% Read a small representation directly from the existing ~100M-pixel MAT.
A=matfile(alsFile);
sx=size(A,'x_common'); sy=size(A,'y_common');
if sx(1)==1, xAll=double(A.x_common(1,:));
else, xAll=double(A.x_common(:,1))'; end
if sy(1)==1, yAll=double(A.y_common(1,:));
else, yAll=double(A.y_common(:,1))'; end
maxPixels=650;
stepX=max(1,ceil(numel(xAll)/maxPixels));
stepY=max(1,ceil(numel(yAll)/maxPixels));
ix=1:stepX:numel(xAll); iy=1:stepY:numel(yAll);
x=xAll(ix); y=yAll(iy);
Z=nan(numel(iy),numel(ix),'single');
for b=1:32:numel(iy)
    k=min(numel(iy),b+31);
    rr=iy(b:k);
    blk=A.Zaligned(rr(1):rr(end),ix(1):ix(end));
    Z(b:k,:)=single(blk(rr-rr(1)+1,ix-ix(1)+1));
end
clear A blk
if x(2)<x(1), x=fliplr(x); Z=fliplr(Z); end
if y(2)<y(1), y=fliplr(y); Z=flipud(Z); end
% IMPORTANT: cpselect shows image ROWS increasing DOWNWARD. Flip the ALS
% raster vertically so its upper edge is geographically NORTH (higher y).
% Accordingly ALS y-coordinate mapping uses yTopDown, NOT y.
yTopDown=fliplr(y);
Znorth=flipud(Z);
q=max(0,min(1,double(Znorth)/1.5));
q(~isfinite(q))=0;
alsPreview=uint8(round(255*q));

% Published figure: use rotated raster for ALL stages, including overlay.
published=rot90(imread(imageFile),-1);

fprintf('ALS preview: %d x %d (north-up) | chart: %d x %d.\n', ...
    size(alsPreview,2),size(alsPreview,1), ...
    size(published,2),size(published,1));
fprintf('\nIn CONTROL POINT SELECTION:\n');
fprintf('  LEFT  = published ice-type map (rotated 90 degrees CW)\n');
fprintf('  RIGHT = 25 Dec ALS (or selected date), north-up\n');
fprintf('  Select 4-8 matching landmarks, widely separated.\n');
fprintf('  Both images must show the SAME physical feature at each pair.\n');
fprintf('  When finished, CLOSE the control point selection tool.\n');
fprintf('  Points will return automatically; no manual copying needed.\n\n');

% Native MATLAB interface: zoom/pan and paired landmark controls are built
% in; no ginput, axes switching, event callbacks, or current-axis issues.
[pubPts,alsPixelPts]=cpselect(published,alsPreview,'Wait',true);
assert(size(pubPts,1)>=4 && size(alsPixelPts,1)==size(pubPts,1), ...
    'Need at least four matching points. Run C12 again and select them.');
pubPts=double(pubPts); alsPixelPts=double(alsPixelPts);
n=size(pubPts,1);

% Fit ONLY in image pixel coordinates. This avoids accidentally mixing ALS
% metres, ALS kilometres, array rows, and rotated published image pixels.
tform=fitgeotrans(pubPts,alsPixelPts,'nonreflectivesimilarity');
fitPixels=transformPointsForward(tform,pubPts);
errPixel=hypot(fitPixels(:,1)-alsPixelPts(:,1), ...
               fitPixels(:,2)-alsPixelPts(:,2));
% Convert each matched landmark to real ALS coordinates for residuals (m).
matchedX=interp1(1:numel(x),x,alsPixelPts(:,1),'linear','extrap');
matchedY=interp1(1:numel(yTopDown),yTopDown,alsPixelPts(:,2),'linear','extrap');
predX=interp1(1:numel(x),x,fitPixels(:,1),'linear','extrap');
predY=interp1(1:numel(yTopDown),yTopDown,fitPixels(:,2),'linear','extrap');
errMetres=hypot(predX-matchedX,predY-matchedY);
rmsMetres=sqrt(mean(errMetres.^2));
fprintf('\nLandmark registration: %d pairs\n',n);
for k=1:n
    fprintf('  %2d: error %.1f preview pixels, %.1f m\n', ...
        k,errPixel(k),errMetres(k));
end
fprintf('RMS: %.1f m | maximum: %.1f m\n',rmsMetres,max(errMetres));
if rmsMetres>75
    warning('Large registration residual. Check selected matching features.');
end

% All 43 registered ridge locations -> ALS image pixel coordinates.
ridgePixels=[interp1(x,1:numel(x),ridgeXY(:,1),'linear','extrap'), ...
    nan(numel(ids),1)];
[sortedY,order]=sort(yTopDown);
ridgePixels(:,2)=interp1(sortedY,order,ridgeXY(:,2),'linear','extrap');
% Warp chart into ALS pixel frame, and draw boundaries/features on top of
% the actual ALS preview to expose incorrect transformations immediately.
ref=imref2d(size(alsPreview));
chartWarp=imwarp(published,tform,'OutputView',ref);
chartMask=imwarp(true(size(published,1),size(published,2)),tform, ...
    'nearest','OutputView',ref);

fig=figure('Name','C12 - CHECK map registration before classifying ridges', ...
    'Color','w','Units','normalized','Position',[.04 .08 .92 .85]);
tiledlayout(fig,1,2,'TileSpacing','compact');
ax1=nexttile; imshow(published,'Parent',ax1); hold(ax1,'on');
ptOnChart=transformPointsInverse(tform,ridgePixels);
% FYI = cyan circles, SYI = yellow solid diamonds. Label SYI only.
plot(ax1,ptOnChart(isFYI,1),ptOnChart(isFYI,2),'o', ...
    'Color',[0 .85 .95],'MarkerSize',5,'LineWidth',1.2);
plot(ax1,ptOnChart(isSYI,1),ptOnChart(isSYI,2),'yd', ...
    'MarkerFaceColor','y','MarkerEdgeColor','k','MarkerSize',9);
for j=find(isSYI)'
    text(ax1,ptOnChart(j,1)+7,ptOnChart(j,2),sprintf('R%d',ids(j)), ...
        'Color','k','FontWeight','bold','BackgroundColor',[1 1 .65]);
end
plot(ax1,pubPts(:,1),pubPts(:,2),'r+','MarkerSize',11,'LineWidth',1.5);
title(ax1,'Published ice types | yellow diamonds: A09 SYI | cyan circles: A09 FYI');

ax2=nexttile;
imshow(alsPreview,'Parent',ax2); hold(ax2,'on');
ho=imshow(chartWarp,'Parent',ax2);
set(ho,'AlphaData',0.32*double(chartMask));
plot(ax2,ridgePixels(isFYI,1),ridgePixels(isFYI,2),'o', ...
    'Color',[0 .85 .95],'MarkerSize',5,'LineWidth',1.1);
plot(ax2,ridgePixels(isSYI,1),ridgePixels(isSYI,2),'yd', ...
    'MarkerFaceColor','y','MarkerEdgeColor','k','MarkerSize',9);
plot(ax2,alsPixelPts(:,1),alsPixelPts(:,2),'rx', ...
    'MarkerSize',12,'LineWidth',1.6);
plot(ax2,fitPixels(:,1),fitPixels(:,2),'c+', ...
    'MarkerSize',12,'LineWidth',1.6);
title(ax2,sprintf('ALS + 32%% ice-chart overlay | RMS %.1f m',rmsMetres));

fprintf('\n%-7s %-5s %12s %12s %11s %12s %12s\n', ...
    'Ridge','Type','X ALS(m)','Y ALS(m)','Anchor dt','X map(px)','Y map(px)');
for j=1:numel(ids)
    iceLabel='FYI'; if isSYI(j),iceLabel='SYI';end
    fprintf('R%-6d %-5s %12.1f %12.1f %11.1f %12.1f %12.1f\n', ...
        ids(j),iceLabel,ridgeXY(j,1),ridgeXY(j,2), ...
        anchorDifferenceDays(j),ptOnChart(j,1),ptOnChart(j,2));
end
fprintf('\nSource classification: processed/ridge_snow_30m.mat (A09).\n');
fprintf('This is NOT an independently derived classification from the map.\n');
fprintf('READ ONLY: no data or figures were saved.\n');
fprintf('Use LEFT to compare ice types and RIGHT to assess registration.\n');
end
