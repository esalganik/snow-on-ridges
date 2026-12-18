% A22 - FIGURE S4: INITIAL RIDGE-SAIL GEOMETRY BY REGION
% (a) Measured width-height pairs (width on x, height on y).
% (b) Mean individual W/H and interquartile range by region;
%     marker symbols also identify (a). Intervals are descriptive, not CIs.
%     Omit intervals for groups with fewer than five paired observations.
% Historical data: Strub-Klein & Sudom (2012), Appendix A.
% Historical means use the actual MOSAiC FYI height interval, with no
% width censoring. MOSAiC means use all initial FYI/SYI reference ridges.
% Filled historical markers = Arctic; open markers = sub-Arctic/temperate.
% Published historical fit is W=5.16H (all regions, full height range).
% MOSAiC FYI line is the robust proportional fit (L1); no SYI fit.
% No regional ALS loading, profile recomputation or extra literature data.
% Place in scripts/. Preferred CSV location: inputs/. The previous
% diagnostics/ location is also supported for backward compatibility.
% Output: figures/FigS4_initial_sail_geometry.png (300 dpi PNG only).
clear; close all


% FIGURE APPEARANCE — edit these values for this figure only.
% Width is the target tight-export width, in inches; height is canvas height.
% Canvas correction is calibrated from the original cropped PNG.
% Fonts in points; reference: Figure 3 (R1). No shared settings file.
sty.width        = 10;     % Target cropped width (approximate)
sty.canvasWidth  = sty.width * 1.05142;
sty.height       = 4.051;  % Independently adjustable canvas height
sty.dpi          = 300;
sty.fontName     = 'Helvetica';
sty.tick         = 10;
sty.label        = 10;
sty.legend       = 9;
sty.panel        = 10;
sty.annotation   = 10;
sty.regionTick   = 10;

%% SETTINGS
saveFigure = true;          % Save PNG only, in the main figures folder
showSubArctic = true;       % Canadian East Coast and Baltic context
xLimits = [0 25];           % display limits only
yLimits = [0 3];
figureName = 'FigS4_initial_sail_geometry.png';
minIQR_N = 5;               % omit descriptive intervals for very small groups

here = fileparts(mfilename('fullpath'));
base = fileparts(here);
inputFile = fullfile(base,'processed','ridge_width_corrected.mat');
if ~isfile(inputFile) && isfile(fullfile(base,'ridge_width_corrected_for_Fig3.mat'))
    inputFile = fullfile(base,'ridge_width_corrected_for_Fig3.mat');
end
% Prefer a versioned literature input in inputs/; support the existing
% diagnostics/ location so moving the script does not break reproducibility.
csvName = 'StrubKlein_2012_appendix_paired_sails.csv';
csvFile = fullfile(base,'inputs',csvName);
if ~isfile(csvFile)
    csvFile = fullfile(base,'diagnostics',csvName);
end
if ~isfile(csvFile)
    csvFile = fullfile(here,csvName);
end
assert(isfile(csvFile), ...
    'Missing %s. Place the original CSV in inputs/ or diagnostics/.',csvName);

%% 1. STRUB-KLEIN PAIRED DATA
SK = readtable(csvFile,'TextType','string');
req = {'Height_m','Width_m','Region','Original_study','Ridge','Cross_section'};
assert(all(ismember(req,SK.Properties.VariableNames)),'Unexpected literature CSV columns.');
SK = SK(isfinite(SK.Height_m)&SK.Height_m>0&isfinite(SK.Width_m)&SK.Width_m>0,:);
SK.Region = strtrim(string(SK.Region));
SK.Study  = strtrim(string(SK.Original_study));
SK.ID     = SK.Study+" | "+SK.Region+" | "+strtrim(string(SK.Ridge));
SK.WH     = SK.Width_m ./ SK.Height_m;
SK = SK(:,{'Height_m','Width_m','WH','Region','Study','ID'});

qBeringChukchi = SK.Region=="Bering-Chukchi";
qBeaufort      = SK.Region=="Beaufort";
qSvalbardBar   = ismember(SK.Region,["Svalbard","Barents"]);
qRussianArctic = SK.Region=="Russian Arctic Ocean";
qCanadaEast    = SK.Region=="East-Coast-Canada";
qBaltic        = SK.Region=="Baltic";
qSubOther      = ismember(SK.Region,["Sea of Azov","Caspian Sea","Offshore Sakhalin"]);
qArctic        = qBeringChukchi | qBeaufort | qSvalbardBar | qRussianArctic;
qSubArctic     = qCanadaEast | qBaltic | qSubOther;
assert(all(qArctic | qSubArctic),'Some SK observations are not classified.');

%% 2. MOSAiC INITIAL GEOMETRY FROM A10
assert(isfile(inputFile),'Missing A10 MAT file. Adjust inputFile at the top.');
L = load(inputFile,'CorrectedObservations');
T = L.CorrectedObservations;
req = {'RidgeID','ScanIndex','AgeDays','H_A35_m','W_min_m','QCpass','IceType'};
assert(all(ismember(req,T.Properties.VariableNames)),'A10 lacks required variables.');
valid = logical(T.QCpass) & isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & isfinite(T.AgeDays);
qRef = valid & abs(double(T.AgeDays))<1e-8;
Q = T(qRef,:);
assert(numel(unique(Q.RidgeID))==height(Q),'Duplicate reference observations.');
assert(all((Q.ScanIndex==1)==(string(Q.IceType)=="SYI")), ...
    'Ice labels differ from the original reference-scan rule.');
M = table(Q.H_A35_m,Q.W_min_m,Q.W_min_m./Q.H_A35_m, ...
    repmat("Central Arctic",height(Q),1),repmat("MOSAiC initial",height(Q),1),string(Q.RidgeID), ...
    'VariableNames',SK.Properties.VariableNames);
qFYI = string(Q.IceType)=="FYI";
qSYI = string(Q.IceType)=="SYI";
F = M(qFYI,:);
Y = M(qSYI,:);
assert(height(F)==34 && height(Y)==9,'Expected 34 FYI and 9 SYI reference ridges.');

%% 3. COMPARISON SAMPLE AND FITS
fitHeightRange = [min(F.Height_m),max(F.Height_m)];
qH = SK.Height_m>=fitHeightRange(1) & SK.Height_m<=fitHeightRange(2);
aSKpaper = 5.16;                 % Fig. 6 of Strub-Klein & Sudom (2012)
aFYI = originFitL1(F);           % Retain the successful v5 fit
qShow = SK.Width_m>=xLimits(1) & SK.Width_m<=xLimits(2) & ...
        SK.Height_m>=yLimits(1) & SK.Height_m<=yLimits(2);

%% 4. GROUPS AND APPEARANCE
% Historical classification follows Section 2 of the original review.
% Svalbard and Barents Sea combined only because the sample is tiny.
% These geographical labels do not imply marginal ice zone conditions.
groups = {qBeringChukchi,qBeaufort,qSvalbardBar,qRussianArctic};
labels = {'Bering / Chukchi','Beaufort Sea','Svalbard / Barents', ...
          'Russian Arctic Ocean'};
cols = [.45 .60 .63; .53 .53 .53; .18 .53 .35; .32 .49 .49];
markers = {'o','^','d','v'};
filled = [true true true true];
classID = ones(1,numel(groups));  % 1 Arctic; 2 sub-Arctic; 3 MOSAiC
if showSubArctic
    groups = [groups,{qCanadaEast,qBaltic,qSubOther}];
    labels = [labels,{'Canadian East Coast','Baltic Sea','Other sub-Arctic'}];
    cols = [cols;.57 .40 .67;.70 .48 .24;.59 .56 .45];
    markers = [markers,{'s','o','p'}];
    filled = [filled,false,false,false];
    classID = [classID,2,2,2];
end
% Remove regions absent from both comparison panels.
keep = cellfun(@(q) any(q & (qShow|qH)),groups);
groups=groups(keep); labels=labels(keep); cols=cols(keep,:);
markers=markers(keep); filled=filled(keep); classID=classID(keep);
nHist = numel(groups);
colF = [.25 .50 .75]; colY = [.85 .40 .20];
labels = [labels,{'MOSAiC FYI','MOSAiC SYI'}];
cols = [cols;colF;colY]; markers = [markers,{'o','s'}];
filled = [filled,true,true]; classID = [classID,3,3];

% Panel b: all height-matched historical pairs, not only visible points.
% The MOSAiC means retain all 34 FYI and 9 SYI reference ridges.
D = cell(nHist+2,1);
for j=1:nHist
    D{j}=SK(groups{j}&qH,:);
end
D{nHist+1}=F; D{nHist+2}=Y;
n = cellfun(@height,D);
meanWH = cellfun(@(t) mean(t.WH),D);
% Interquartile ranges describe the spread of individual W/H measurements.
% They are not confidence intervals and are not centered on the mean.
q25 = nan(size(meanWH)); q75 = nan(size(meanWH));
for j=1:numel(D)
    if n(j)>=minIQR_N
        quartiles=prctile(D{j}.WH,[25 75]);
        q25(j)=quartiles(1); q75(j)=quartiles(2);
    end
end

fprintf('\nRidge-sail geometry: historical means matched to FYI height %.3f--%.3f m\n', ...
    fitHeightRange(1),fitHeightRange(2));
fprintf('Published historical fit: W = %.2fH (full compilation)\n',aSKpaper);
fprintf('MOSAiC FYI robust fit: W = %.2fH\n',aFYI);
fprintf('Panel b: mean individual W/H; no width censoring.\n');
fprintf('MOSAiC means use all reference observations, including SYI outside the FYI height interval.\n');
fprintf('%-26s %6s %8s %8s %8s %8s %8s\n', ...
    'Group','N','Mean H','Mean WH','Median WH','P25','P75');
for j=1:numel(D)
    t=D{j};
    fprintf('%-26s %6d %8.2f %8.2f %8.2f %8.2f %8.2f\n', ...
        labels{j},height(t),mean(t.Height_m),mean(t.WH),median(t.WH),q25(j),q75(j));
end
for j=1:nHist
    fprintf('%s: %d visible pairs in panel a; %d height-matched pairs in panel b.\n', ...
        labels{j},nnz(groups{j}&qShow),n(j));
end

%% 5. FIGURE
% Manual positions give panel (b) room for the regional labels. Panel (b)
% doubles as the symbol key, so no large scatter legend is needed.
fig=figure('Color','w','Name','Initial sail geometry by region', ...
    'Units','inches','Position',[1 1 sty.canvasWidth sty.height], ...
    'DefaultAxesFontName',sty.fontName, ...
    'DefaultTextFontName',sty.fontName, ...
    'DefaultAxesFontUnits','points', ...
    'DefaultTextFontUnits','points');
axA=axes(fig,'Position',[.065 .15 .445 .76]); hold(axA,'on');
axB=axes(fig,'Position',[.72 .15 .25 .76]); hold(axB,'on');

% (a) Historical points, followed by two reference lines and MOSAiC.
for j=1:nHist
    q=groups{j}&qShow;
    if ~any(q), continue; end
    drawMarker(axA,SK.Width_m(q),SK.Height_m(q),cols(j,:),markers{j}, ...
        filled(j),24,false);
end
h=yLimits;
lineSK=plot(axA,aSKpaper*h,h,'--','Color',[.29 .29 .29],'LineWidth',1.45);
h=[min(F.Height_m),max(F.Height_m)];
lineF=plot(axA,aFYI*h,h,'-','Color',colF,'LineWidth',1.65);
drawMarker(axA,F.Width_m,F.Height_m,colF,'o',true,39,true);
drawMarker(axA,Y.Width_m,Y.Height_m,colY,'s',true,45,true);
xlim(axA,xLimits); ylim(axA,yLimits);
xticks(axA,0:5:25); yticks(axA,0:.5:3);
xlabel(axA,'Sail width (m)'); ylabel(axA,'Sail height (m)');
set(axA,'FontSize',sty.tick,'TickDir','in','Box','on','LineWidth',.85,'Layer','top');
lg=legend(axA,[lineSK,lineF],{sprintf('Strub-Klein & Sudom (2012): W = %.2fH',aSKpaper), ...
    sprintf('MOSAiC FYI: W = %.2fH',aFYI)},'Location','southeast', ...
    'FontSize',sty.legend,'Box','off','Interpreter','none');

% (b) Mean W/H; matching the markers in panel (a) identifies every group.
% Numbers on the right are mean W/H, not slopes or ratios of means.
% Horizontal lines show the 25th--75th percentiles, not uncertainty in
% the mean. Historical cross-sections are not necessarily independent.
N=numel(D); ypos=N:-1:1;
rightEdge = meanWH;
qInterval = isfinite(q75);
rightEdge(qInterval) = max(meanWH(qInterval),q75(qInterval));
xMax = max(10,2*ceil((max(rightEdge(isfinite(rightEdge)))+1.25)/2));
xlim(axB,[0 xMax]); ylim(axB,[.5 N+.5]);
for j=1:N-1
    if classID(j)~=classID(j+1)
        yy=(ypos(j)+ypos(j+1))/2;
        plot(axB,[0 xMax],[yy yy],'-','Color',[.87 .87 .87],'LineWidth',.65, ...
            'HandleVisibility','off');
    end
end
for j=1:N
    if n(j)==0, continue; end
    isMos=classID(j)==3;
    if isfinite(q25(j)) && isfinite(q75(j))
        plot(axB,[q25(j) q75(j)],[ypos(j) ypos(j)],'-', ...
            'Color',cols(j,:),'LineWidth',1.2,'HandleVisibility','off');
    end
    drawMarker(axB,meanWH(j),ypos(j),cols(j,:),markers{j},filled(j), ...
        42+10*isMos,isMos);
    text(axB,rightEdge(j)+.25,ypos(j),sprintf('%.2f',meanWH(j)), ...
        'FontSize',sty.annotation,'Color',[.18 .18 .18],'VerticalAlignment','middle', ...
        'HorizontalAlignment','left');
end
labelN=cell(1,N);
for j=1:N
    labelN{j}=sprintf('%s (%d)',labels{j},n(j));
end
set(axB,'YTick',1:N,'YTickLabel',fliplr(labelN),'TickLabelInterpreter','none', ...
    'XTick',0:2:xMax,'FontSize',sty.regionTick,'TickDir','in','Box','on', ...
    'LineWidth',.85,'Layer','top');
xlabel(axB,'Mean W/H');
axB.XGrid='on'; axB.YGrid='off'; axB.GridAlpha=.065;

axA.XLabel.FontSize = sty.label;
axA.YLabel.FontSize = sty.label;
axB.XLabel.FontSize = sty.label;
% Panel labels: same outside-upper-left convention as A18.
axesAll = [axA axB];
letters = {'(a)','(b)'};
for j = 1:2
    text(axesAll(j),-0.06,1.025,letters{j}, ...
        'Units','normalized','FontSize',sty.panel, ...
        'Clipping','off','HorizontalAlignment','left', ...
        'VerticalAlignment','bottom');
end

%% 6. SAVE PNG ONLY
if saveFigure
    outDir=fullfile(base,'figures');
    if ~isfolder(outDir), mkdir(outDir); end
    exportgraphics(fig,fullfile(outDir,figureName),'Resolution',sty.dpi);
    fprintf('\nFigure saved to %s\n',fullfile(outDir,figureName));
else
    fprintf('\nFigure not saved (saveFigure=false).\n');
end

%% LOCAL FUNCTIONS
function a=originFitL1(T)
    H=T.Height_m(:); W=T.Width_m(:);
    a=fminbnd(@(x) sum(abs(W-x.*H)),0,max(W./H)*1.05);
end
function hp=drawMarker(ax,x,y,c,m,filled,sz,isMos)
    if isMos
        hp=scatter(ax,x,y,sz,c,m,'filled','MarkerEdgeColor','w','LineWidth',.4);
    elseif filled
        hp=scatter(ax,x,y,sz,c,m,'filled','MarkerEdgeColor','none','MarkerFaceAlpha',.8);
    else
        hp=scatter(ax,x,y,sz,c,m,'MarkerFaceColor','none','LineWidth',1.0);
    end
end
