% Initial FYI sail geometry: conservative snow-depth-only extrapolation.
% Place in diagnostics/. Read-only: uses existing A10 and A13 output.
% No changes to ridge detection, threshold or ALS profiles.
clear; clc; close all

saveFigure = false;
base = fileparts(fileparts(mfilename('fullpath')));
fRidge = fullfile(base,'processed','ridge_width_corrected.mat');
fIMB = fullfile(base,'processed','A13_IMB_snow_ice_processed.mat');
zBoundary = 0.45; % Existing A10 boundary above global modal snow freeboard
historicalFit = 5.16;
assert(isfile(fRidge),'Missing A10 output: %s',fRidge);
assert(isfile(fIMB),'Missing A13 output: %s',fIMB);

%% Initial FYI ridges (same selection as Figure S4)
L = load(fRidge,'CorrectedObservations');
T = L.CorrectedObservations;
q = T.QCpass & abs(T.AgeDays)<1e-8 & string(T.IceType)=="FYI" & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.W_min_m) & T.W_min_m>0;
T = T(q,:);
assert(height(T)==34 && numel(unique(T.RidgeID))==34, ...
    'Expected the same 34 initial FYI ridges as Figure S4.');
H = double(T.H_A35_m);
W = double(T.W_min_m);
assert(all(H>zBoundary),'Sail crest must be above the width boundary.');
refDate = dateshift(T.Date,'start','day');
if ~isempty(refDate.TimeZone), refDate.TimeZone=''; end

%% Daily mean non-ridge IMB snow depth (same selection as A18)
I = load(fIMB,'imbTime','buoySnowCM','labels','snowIncluded');
t = dateshift(datetime(I.imbTime(:)),'start','day');
if ~isempty(t.TimeZone), t.TimeZone=''; end
snow = double(I.buoySnowCM);
labels = strtrim(string(I.labels(:)));
included = logical(I.snowIncluded(:));
assert(isequal(size(snow),[numel(labels),numel(t)]), ...
    'Unexpected IMB matrix dimensions.');
snow(~included,:) = NaN;
snow(~isfinite(snow) | snow<0) = NaN;
ridgeIDs = ["DTC11","DTC12","DTC15","DTC22","DTC24","DTC25","DTC26","T60","T61"];
deformedIDs = ["DTC16","DTC23","DTC31","DTC32","T79"];
levelIDs = ["DTC08","DTC09","DTC10","DTC20","DTC33","DTC44","T63","T70"];
thickIDs = ["T62","T63","T64","T66","T70","T58","T67","T74","T75","T76"];
thickM = [0.82,1.06,1.74,0.40,0.45,1.57,1.44,1.67,1.65,1.51];
nonRidge = included & ismember(labels,[levelIDs,thickIDs(thickM<2)]) & ...
    ~ismember(labels,[ridgeIDs,deformedIDs]);
hs = nan(height(T),1);
nIMB = zeros(height(T),1);
for k=1:height(T)
    buoyMean = mean(snow(nonRidge,t==refDate(k)),2,'omitnan');
    valid = isfinite(buoyMean);
    nIMB(k) = nnz(valid);
    if nIMB(k)>=2
        hs(k) = mean(buoyMean(valid))/100; % cm -> m
    end
end
assert(all(isfinite(hs)), ...
    'Missing daily non-ridge IMB snow depth for one or more FYI reference dates.');

%% Conservative triangular extrapolation by IMB snow depth only
% Global modal snow freeboard = 0; measured boundary = +0.45 m.
% Extend the apparent straight flanks only to z = 0.45 - hs,
% not to the surrounding level-ice surface at z = -hs.
% Keep the original crest height and datum for comparison with Figure S4.
% This is a geometric sensitivity estimate, not a snow-free ice retrieval.
Hice = H;
Wice = W .* (1 + hs./(H-zBoundary));
WH = W./H;
WHice = Wice./Hice;

%% Compare identical ridges before and after extrapolation
fitL1 = @(w,h) fminbnd(@(a) sum(abs(w-a.*h)),0,1.05*max(w./h));
fitOLS = @(w,h) sum(w.*h)/sum(h.^2);
a0 = fitL1(W,H);
a1 = fitL1(Wice,Hice);
b0 = fitOLS(W,H);
b1 = fitOLS(Wice,Hice);
R = table(T.RidgeID,refDate,nIMB,hs,H,W,WH,Hice,Wice,WHice, ...
    'VariableNames',{'RidgeID','ReferenceDate','N_IMB','Snow_m', ...
    'H_original_m','W_original_m','WH_original','H_extrap_m','W_extrap_m','WH_extrap'});
disp(R)
summary = table([mean(H);mean(Hice)],[mean(W);mean(Wice)], ...
    [mean(WH);mean(WHice)],[a0;a1],[b0;b1], ...
    'VariableNames',{'Mean_H_m','Mean_W_m','Mean_WH','Robust_fit','OLS_fit'}, ...
    'RowNames',{'Original','Snow-depth-only'});
disp(summary)
fprintf('N = %d; mean reference IMB snow depth = %.1f cm\n',height(T),100*mean(hs));
fprintf('Published historical coefficient: %.2f (OLS)\n',historicalFit);
fprintf('Original robust fit: %.2f; snow-depth-only robust fit: %.2f\n',a0,a1);
fprintf('Original OLS fit: %.2f; snow-depth-only OLS fit: %.2f\n',b0,b1);
fprintf('Mean individual width increase: %.1f%%\n',100*mean(Wice./W-1));
fprintf('Mean individual W/H increase: %.1f%%\n',100*mean(WHice./WH-1));

%% Simple comparison plot, width on x, height on y
fig=figure('Color','w','Position',[100 100 780 510]);
ax=axes(fig); hold(ax,'on');
for k=1:height(T)
    plot(ax,[W(k) Wice(k)],[H(k) Hice(k)],'-','Color',[.8 .8 .8], ...
        'HandleVisibility','off');
end
p1=scatter(ax,W,H,40,[.25 .50 .75],'filled');
p2=scatter(ax,Wice,Hice,40,[.85 .40 .20],'filled');
y=linspace(0,1.05*max(Hice),100);
p3=plot(ax,a0*y,y,'-','Color',[.25 .50 .75],'LineWidth',1.6);
p4=plot(ax,a1*y,y,'-','Color',[.85 .40 .20],'LineWidth',1.6);
p5=plot(ax,historicalFit*y,y,'k--','LineWidth',1.4);
xlabel(ax,'Sail width (m)'); ylabel(ax,'Sail height (m)');
xlim(ax,[0 1.05*max([W;Wice;a0*y(:);a1*y(:);historicalFit*y(:)])]);
ylim(ax,[0 max(y)]);
legend(ax,[p1 p2 p3 p4 p5],{'Original FYI','Snow-depth-only FYI', ...
    sprintf('Original: W = %.2fH',a0),sprintf('Snow-depth-only: W = %.2fH',a1), ...
    'Strub-Klein & Sudom (2012): W = 5.16H'}, ...
    'Location','southeast','Box','off');
set(ax,'FontSize',11,'TickDir','in','Box','on');
if saveFigure
    outDir=fullfile(base,'figures');
    if ~isfolder(outDir), mkdir(outDir); end
    exportgraphics(fig,fullfile(outDir,'diagnostic_initial_sail_snow_only.png'),'Resolution',300);
end
