clear; close all

% ========================================================================
% A11 - ORIENTATION-CORRECTED REGIONAL RIDGE MORPHOLOGY
% FULL-SCAN MODAL FREEBOARD AND REGIONAL QC MASKS.
% Modal thresholds are inherited from the FULL-SCAN-MODE A1 detections.
% Uses the same A13 exclusion polygons as the masked A1 processing.
% Masks are applied to width-measurement tiles and valid-length grids;
% original ALS files are never modified.
%
% Source: MASKED A1 accepted transect CROSSINGS (not distinct ridge objects).
% Same-crest width at mode + 0.45 m: shortest VALID profile among
% 0:15:165 degrees, also including exactly reproduced original A1 width.
% Sail heights, A1 detection counts, original spacing are NOT changed.
%
% Saves ONE reusable MAT with:
%   CorrectedCrossings  every original A1 crossing and its corrected width,
%                       W/H, FYI/SYI classification and QC data
%   RegionalSummary    scan x FYI/SYI: geometry, densities, spacing,
%                       width-sum proxy and distribution quantiles
%   HeightClassSummary same statistics by sail-height class
%   Distributions      counts + histogram edges for H, W, W/H, old/new
%   HeightClassDistributions  W and W/H histograms by height class
%   RegionLengths      exact A1 valid-transect lengths split by SYI POLYGON
%   CorrectedDirectionalStats  A1 directional spacing plus corrected geometry
%   DirectionalStatsA1, ScanSummaryA1  untouched regional metadata
%   Settings           provenance and definitions
%
% Output: ONE MASKED MAT; no intermediate diagnostic figure.
% Requires a COMPLETED masked A1 output with the same exact QC polygons.
% No new ridge detection, no CSV, no snow regression.
% Inputs are resolved relative to the repository root.
%
% NOTE: Crossing counts across angles are NOT independent ridge counts.
% The corrected MINIMUM is not guaranteed to be a crest-normal width at
% branching/complex sails. Width-sum coverage is not union area.
% ========================================================================

% ================================ SETTINGS ===============================
regional_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'processed','regional');
tracking_dir = fileparts(fileparts(mfilename('fullpath')));
als_dir = fullfile(tracking_dir,'processed','ALS_large_colocated');
a1_file = fullfile(regional_dir,'regional_ridge_statistics_40ridge_dates_v4_masked_fullscan_mode.mat');
mask_file = fullfile(tracking_dir,'inputs','SYI_mask.mat');
qc_mask_file = fullfile(tracking_dir,'inputs','ALS_regional_QC_masks.mat');
output_mat = fullfile(regional_dir,'regional_minimum_width_all_scans_masked_fullscan_mode.mat');

angles_deg = 0:15:165;
profile_half_length_m = 65;
profile_step_m = 0.5;
width_limits_m = [1 60];
min_valid_directions = 6;
original_reproduction_abs_m = 1;
original_reproduction_frac = 0.15;
tile_size_m = 400;
enableBatchedWidths = true; % false restores scalar directional profiles

% For ice-type-specific density and spacing, partition valid A1 transect
% lengths using the supplied SYI polygon. Reuse compatible cached lengths.
calculate_polygon_lengths = true;
force_recalculate_lengths = false;
length_batch_size = 60;
length_check_tolerance = 0.002; % 0.2% vs original A1 length

height_edges = [0.6 1.0 1.5 Inf];
height_labels = { '0.6-1.0', '1.0-1.5', '>=1.5' };
hist_height_edges = [0:0.1:4 Inf];
hist_width_edges = [0:1:60 Inf];
hist_WH_edges = [0:0.5:50 Inf];
% ========================================================================

assert(isfile(a1_file),'Missing A1 MAT: %s',a1_file);
assert(isfile(mask_file),'Missing SYI mask: %s',mask_file);
assert(isfile(qc_mask_file),'Missing A13 QC masks: %s',qc_mask_file);
assert(isfolder(als_dir),'Missing ALS folder: %s',als_dir);

A = load(a1_file,'CrossingStats','DirectionalStats','ScanSummary', ...
    'ridge_width_offset','transect_angles_deg','transect_spacing_m', ...
    'profile_sampling_m','QCMasks','FullScanModeSettings');
% Read optional cache fields only if present (older A1 products still work).
cacheVars=whos('-file',a1_file);
cacheNames=intersect({'ValidSegmentCache','minimum_profile_segment_m'}, ...
    {cacheVars.name});
if ~isempty(cacheNames)
    extra=load(a1_file,cacheNames{:});
    for k=1:numel(cacheNames), A.(cacheNames{k})=extra.(cacheNames{k}); end
    clear extra
end
P = load(mask_file,'syi_x','syi_y');
Q = load(qc_mask_file,'Masks');
assert(isfield(A,'QCMasks') && isstruct(A.QCMasks), ...
    'Masked A1 output lacks QCMasks. Run masked A1 first.');
assert(isfield(Q,'Masks') && isstruct(Q.Masks), ...
    'A13 QC mask file lacks Masks structure.');
QCMasks = A.QCMasks;
assert(isequaln(QCMasks,Q.Masks), ...
    ['The A13 QC polygons differ from those used in masked A1. ', ...
     'Rerun masked A1 before masked A11.']);
if ~isempty(QCMasks)
    assert(all(isfield(QCMasks,{'Date','ALSFile','Polygons'})), ...
        'QC mask entries must have Date, ALSFile and Polygons.');
end
fprintf('Verified %d A13 QC mask entries against masked A1.\n', ...
    numel(QCMasks));
clear Q
% Verify that this A1 file really uses the saved full-scan modes,
% and the saved values have not changed since A1 was processed.
assert(isfield(A,'FullScanModeSettings'), ...
    'A1 input has no full-scan mode provenance: run full-scan-mode A1.');
mode_provenance=A.FullScanModeSettings;
whole_mode_file=fullfile(tracking_dir,'processed','ALS_whole_scan_modal_freeboard.mat');
assert(isfile(whole_mode_file), ...
    'Missing saved whole-scan modes: %s',whole_mode_file);
WM=load(whole_mode_file,'scan_times','modal_freeboard');
whole_dates=dateshift(WM.scan_times(:),'start','day');
whole_modes=double(WM.modal_freeboard(:));
assert(numel(unique(whole_dates))==numel(whole_dates), ...
    'Whole-scan mode dates are not unique.');
assert(strcmp(mode_provenance.SourceFile,whole_mode_file), ...
    'A1 used a different whole-scan mode source file.');
[have,loc]=ismember(mode_provenance.ScanDate(:),whole_dates);
assert(all(have) && ...
    isequaln(whole_modes(loc),double(mode_provenance.Mode_m(:))), ...
    'Whole-scan mode data have changed since A1: rerun full-scan A1.');
assert(all(ismember(mode_provenance.ScanIndex,A.ScanSummary.ScanIndex)), ...
    'Saved A1 mode lookup contains an unknown scan index.');
for k=1:numel(mode_provenance.ScanIndex)
    ii=A.DirectionalStats.ScanIndex==mode_provenance.ScanIndex(k);
    assert(any(ii) && all(abs(double(A.DirectionalStats.ModalFreeboard(ii)) ...
        -mode_provenance.Mode_m(k))<1e-9), ...
        'A1 threshold inconsistency for scan %d.', ...
        mode_provenance.ScanIndex(k));
end
fprintf('Verified %d full-scan modes against saved A1 thresholds.\n', ...
    numel(mode_provenance.ScanIndex));
clear WM whole_dates whole_modes loc have
reqA = {'CrossingStats','DirectionalStats','ScanSummary', ...
        'transect_spacing_m','profile_sampling_m'};
assert(all(isfield(A,reqA)),'A1 MAT lacks required data/metadata.');
assert(all(isfield(P,{'syi_x','syi_y'})), ...
    'SYI_mask.mat must contain syi_x and syi_y.');
C=A.CrossingStats; D=A.DirectionalStats; S=A.ScanSummary;
reqC={'ScanIndex','Date','Angle_deg','CrestX_m','CrestY_m', ...
      'WidthFixed_m','Height_m','WH'};
reqD={'ScanIndex','Angle_deg','TransectLength_km', ...
      'NDetectedRidges','NSpacingPairs','PeakToPeakSpacingSum_m'};
assert(all(ismember(reqC,C.Properties.VariableNames)), ...
    'A1 CrossingStats fields missing.');
assert(all(ismember(reqD,D.Properties.VariableNames)), ...
    'A1 DirectionalStats spacing fields missing.');
assert(all(ismember({'ScanIndex','Date'},S.Properties.VariableNames)), ...
    'A1 ScanSummary fields missing.');

px=double(P.syi_x(:)); py=double(P.syi_y(:));
assert(numel(px)==numel(py) && numel(px)>=3 && ...
       all(isfinite(px)) && all(isfinite(py)), ...
       'SYI polygon coordinates are invalid.');
if px(end)~=px(1) || py(end)~=py(1)
    px(end+1)=px(1); py(end+1)=py(1);
end

[dates,order]=sort(S.Date(:));
scan_indices=S.ScanIndex(order);
nScan=numel(scan_indices);
assert(nScan==numel(unique(scan_indices)) && nScan>0, ...
    'ScanSummary has no unique scan indices.');

als_files=dir(fullfile(als_dir,'ALS_colocated_*.mat'));
[~,ord]=sort({als_files.name}); als_files=als_files(ord);
assert(max(scan_indices)<=numel(als_files), ...
    'A1 scan index exceeds number of ALS files.');

width_offset=0.45;
if isfield(A,'ridge_width_offset')
    width_offset=double(A.ridge_width_offset);
end
minimum_segment_m=20;
if isfield(A,'minimum_profile_segment_m')
    minimum_segment_m=double(A.minimum_profile_segment_m);
end

% Only use endpoints if their scan order, settings and source files match.
useSegmentCache=false;
if isfield(A,'ValidSegmentCache')
    V=A.ValidSegmentCache;
    required={'ScanAngle','Segments','ALSNames','ALSBytes','ALSModified', ...
        'MinimumSegment_m','TransectSpacing_m','ProfileSampling_m'};
    if isstruct(V) && isscalar(V) && all(isfield(V,required))
        useSegmentCache=isequal(V.ScanAngle,[D.ScanIndex D.Angle_deg]) && ...
            iscell(V.Segments) && numel(V.Segments)==height(D) && ...
            isequal(V.ALSNames,{als_files.name}) && ...
            isequal(V.ALSBytes,[als_files.bytes]) && ...
            isequal(V.ALSModified,[als_files.datenum]) && ...
            isequal(V.MinimumSegment_m,minimum_segment_m) && ...
            isequal(V.TransectSpacing_m,double(A.transect_spacing_m)) && ...
            isequal(V.ProfileSampling_m,double(A.profile_sampling_m));
    end
    clear V
end
if useSegmentCache
    fprintf('Using exact A1 valid segment endpoints; no second ALS length interpolation.\n');
else
    fprintf('No compatible A1 segment cache; using original valid-length reconstruction.\n');
end

% Preserve full original A1 row ordering, so all crossings can be joined
% unambiguously to original A1 data and directional metadata.
nC=height(C);
X=double(C.CrestX_m(:)); Y=double(C.CrestY_m(:));
W0=double(C.WidthFixed_m(:)); H=double(C.Height_m(:));
A0=double(C.Angle_deg(:));
scanC=C.ScanIndex;
valid0=isfinite(X)&isfinite(Y)&isfinite(W0)&W0>0& ...
       isfinite(H)&H>=height_edges(1)&isfinite(A0)& ...
       isfinite(double(C.WH(:)));
ice_type=ones(nC,1,'uint8');
ice_type(valid0 & inpolygon(X,Y,px,py))=2; % FYI=1 SYI=2
Wmin=nan(nC,1);
nDirs=zeros(nC,1,'uint8');
reproduced=false(nC,1);

% Validate/reuse polygon-resolved MASKED valid transect lengths.
% Include QC polygons and A1 file metadata in the cache fingerprint.
a1_metadata=dir(a1_file);
length_settings=struct('ScanAngle',[D.ScanIndex D.Angle_deg], ...
    'OriginalLength_km',D.TransectLength_km, ...
    'PolygonX',px,'PolygonY',py, ...
    'ScanIndices',scan_indices, ...
    'ScanDates',dates, ...
    'TransectSpacing_m',double(A.transect_spacing_m), ...
    'ProfileSampling_m',double(A.profile_sampling_m), ...
    'MinimumSegment_m',minimum_segment_m, ...
    'ALSNames',{ {als_files.name} }, ...
    'ALSBytes',[als_files.bytes], ...
    'QCMasks',{QCMasks}, ...
    'MaskedA1Bytes',a1_metadata.bytes, ...
    'MaskedA1Modified',a1_metadata.datenum);
RegionLengths=table();
if calculate_polygon_lengths && isfile(output_mat) && ...
        ~force_recalculate_lengths
    try
        cache=load(output_mat,'RegionLengths','LengthCacheSettings');
        if isfield(cache,'LengthCacheSettings') && ...
                isequaln(cache.LengthCacheSettings,length_settings) && ...
                isfield(cache,'RegionLengths') && ...
                height(cache.RegionLengths)==height(D)
            RegionLengths=cache.RegionLengths;
            fprintf('Reusing saved polygon-resolved A1 transect lengths.\n');
        end
    catch ME
        fprintf('Existing length cache unavailable: %s\n',ME.message);
    end
end

fprintf('\n==============================================================\n');
fprintf('A11 MINIMUM VALID SAIL WIDTH - ALL %d SCANS\n',nScan);
fprintf('==============================================================\n');
fprintf('A1 crossings %d, FYI/SYI from %d-vertex polygon.\n', ...
    nC,numel(px)-1);
fprintf('Minimum among %d directions plus exactly reproduced A1 width.\n', ...
    numel(angles_deg));
fprintf('Preserves original ridge detections, heights, and spacing.\n');

tAll=tic;
q=-profile_half_length_m:profile_step_m:profile_half_length_m;
ic=(numel(q)+1)/2;
assert(ic==round(ic),'Profile sampling must put crest at center.');
angrad=deg2rad(angles_deg(:));
dx=cos(angrad)*q; dy=sin(angrad)*q;
nAngles=numel(angles_deg);

% Assemble row-summary output incrementally (compact tables).
summaryRows=cell(nScan*2,1);
classRows=cell(nScan*2*(numel(height_edges)-1),1);
distRows=cell(nScan*2,1);
classDistRows=cell(nScan*2*(numel(height_edges)-1),1);

for is=1:nScan
    sid=scan_indices(is);
    date=dates(is);
    idx=find(scanC==sid & valid0);
    fprintf('\n[%d/%d] %s: %d eligible A1 crossings\n', ...
        is,nScan,datestr(date,'yyyy-mm-dd'),numel(idx));
    als_file=fullfile(als_files(sid).folder,als_files(sid).name);
    G=load(als_file,'x_common','y_common','scan_time');
    assert(isfield(G,'x_common') && isfield(G,'y_common') && ...
        isfield(G,'scan_time'),'ALS grid lacks axis/time fields.');
    assert(dateshift(G.scan_time(1),'start','day')== ...
        dateshift(date,'start','day'), ...
        'ALS file does not match A1 date %s',datestr(date));
    xgrid=double(G.x_common(:)');
    ygrid=double(G.y_common(:)');
    clear G

    % Retrieve precisely the polygons used by masked A1 for this survey.
    polygon_rows=find(arrayfun(@(e) ...
        dateshift(e.Date,'start','day') == ...
        dateshift(date,'start','day'),QCMasks));
    assert(numel(polygon_rows)<=1, ...
        'Duplicate A13 QC mask entries for %s.',datestr(date));
    polygons={};
    if ~isempty(polygon_rows)
        entry=QCMasks(polygon_rows);
        assert(strcmpi(char(entry.ALSFile),als_files(sid).name), ...
            'QC mask ALS filename mismatch for scan %d.',sid);
        polygons=entry.Polygons;
        assert(iscell(polygons), ...
            'QC polygons for scan %d must be a cell array.',sid);
    end
    fprintf('  QC polygons for this survey: %d\n',numel(polygons));

    di=D.ScanIndex==sid;
    mode=median(D.ModalFreeboard(di),'omitnan');
    assert(isfinite(mode),'No modal freeboard for scan %d.',sid);
    threshold=mode+width_offset;
    fprintf('  Threshold %.3f m. Original directions %s deg.\n', ...
        threshold,mat2str(unique(double(D.Angle_deg(di)))'));

    tWidth=tic;
    useBatchedWidths=enableBatchedWidths; batchGuardDone=false;
    nBatchDirections=0; nExtendedDirections=0;
    if ~isempty(idx)
        [~,~,tile_id]=unique([floor(X(idx)/tile_size_m) ...
                              floor(Y(idx)/tile_size_m)],'rows');
        [tile_sorted,ord]=sort(tile_id);
        begins=[1;find(diff(tile_sorted))+1];
        ends=[begins(2:end)-1;numel(idx)];
        M=matfile(als_file);
        for b=1:numel(begins)
            rows=idx(ord(begins(b):ends(b)));
            halo=profile_half_length_m+3;
            ix=find(xgrid>=min(X(rows))-halo & ...
                    xgrid<=max(X(rows))+halo);
            iy=find(ygrid>=min(Y(rows))-halo & ...
                    ygrid<=max(Y(rows))+halo);
            if numel(ix)<3 || numel(iy)<3, continue; end
            Z=M.Zaligned(iy(1):iy(end),ix(1):ix(end));
            xc=xgrid(ix(1):ix(end));
            yc=ygrid(iy(1):iy(end));
            % Apply masks to the local ALS tile BEFORE interpolation.
            % Use the original full-resolution grid coordinates; avoid
            % loading or building the full 5x5 km grid for width QC.
            if ~isempty(polygons)
                Z=apply_qc_polygons(Z,xc,yc,polygons);
            end
            if xc(1)>xc(end),xc=fliplr(xc); Z=fliplr(Z);end
            if yc(1)>yc(end),yc=fliplr(yc); Z=flipud(Z);end
            F=griddedInterpolant({yc,xc},Z,'linear','none');
            clear Z xc yc

            % Batch the original directional profiles. The short first pass
            % uses a subset of the original coordinates, not coarser sampling.
            % Only unresolved directions need the remaining full profile.
            batchCrossings=128;
            for k0=1:batchCrossings:numel(rows)
                rr=rows(k0:min(k0+batchCrossings-1,numel(rows)));
                if useBatchedWidths
                    [widths,nExtended]=regional_batch_widths(F,X(rr),Y(rr),dx,dy,q,ic, ...
                        threshold,width_limits_m);
                    nBatchDirections=nBatchDirections+numel(widths);
                    nExtendedDirections=nExtendedDirections+nExtended;
                    if ~batchGuardDone
                        % Check batched widths against the scalar calculation
                        % before using batches for the remainder of this survey.
                        check=1:min(32,numel(rr));
                        ref=scalar_directional_widths(F,X(rr(check)),Y(rr(check)), ...
                            dx,dy,q,ic,threshold,width_limits_m);
                        useBatchedWidths=isequaln(widths(check,:),ref);
                        batchGuardDone=true;
                        if useBatchedWidths
                            fprintf('  Batched widths: exact scalar check passed (%d crossings).\n',numel(check));
                        else
                            warning('ridge:WidthBatchMismatch', ...
                                'Batched scalar check differed; using scalar directional widths for this survey.');
                        end
                    end
                end
                if ~useBatchedWidths
                    widths=scalar_directional_widths(F,X(rr),Y(rr),dx,dy,q,ic, ...
                        threshold,width_limits_m);
                end
                nValid=sum(isfinite(widths),2);
                nDirs(rr)=uint8(nValid);
                [err,nearest]=min(abs(A0(rr)-angles_deg(:).'),[],2);
                old_grid=widths(sub2ind(size(widths),(1:numel(rr))',nearest));
                % Preserve the original scalar path for nonstandard angles.
                for jj=find(err>=1e-7).'
                    ii=rr(jj);
                    theta=deg2rad(A0(ii));
                    zo=F(Y(ii)+sin(theta)*q,X(ii)+cos(theta)*q);
                    old_grid(jj)=width_from_crest(zo,q,ic, ...
                        threshold,width_limits_m);
                end
                rep=isfinite(old_grid) & ...
                    abs(old_grid-W0(rr)) <= max( ...
                    original_reproduction_abs_m, ...
                    original_reproduction_frac*W0(rr));
                reproduced(rr)=rep;
                use=rep & nValid>=min_valid_directions;
                if any(use)
                    Wmin(rr(use))=min(W0(rr(use)), ...
                        min(widths(use,:),[],2,'omitnan'));
                end
            end
            clear F
            if mod(b,max(1,ceil(numel(begins)/4)))==0 || b==numel(begins)
                fprintf('  Width tiles %d/%d (%.1f s)\n', ...
                    b,numel(begins),toc(tWidth));
            end
        end
    end
    if useBatchedWidths && nBatchDirections>0
        fprintf('  Short profiles resolved %.1f%% of directions; %.1f%% extended to full length.\n', ...
            100*(1-nExtendedDirections/nBatchDirections), ...
            100*nExtendedDirections/nBatchDirections);
    end
    qc=isfinite(Wmin(idx));
    fprintf('  A1 width reproduced %d/%d, QC usable %d/%d, %.1f s\n', ...
        nnz(reproduced(idx)),numel(idx),nnz(qc),numel(idx),toc(tWidth));
    assert(~any(double(Wmin(idx(qc)))>W0(idx(qc))+1e-6), ...
        'Corrected width unexpectedly exceeds A1 width.');

    % Exact A1-length splitting by SYI polygon. This retains valid empty
    % transects (unlike estimating length from locations of detected crests).
    if calculate_polygon_lengths && isempty(RegionLengths)
        % Fill row-aligned table one survey at a time.
        if is==1
            RegionLengths=table(D.ScanIndex,D.Angle_deg, ...
                nan(height(D),1),nan(height(D),1), ...
                'VariableNames',{'ScanIndex','Angle_deg','FYI_m','SYI_m'});
        end
    end
    if calculate_polygon_lengths && ...
            any(isnan(RegionLengths.FYI_m(di)))
        fprintf('  Reconstructing polygon-specific VALID transect lengths...\n');
        tLengths=tic;
        if useSegmentCache
            [Lf,Ls]=partition_cached_segments(A.ValidSegmentCache.Segments(di), ...
                D.Angle_deg(di),D.TransectLength_km(di)*1000, ...
                px,py,minimum_segment_m,length_check_tolerance);
        else
            [Lf,Ls]=regional_valid_lengths(als_file,xgrid,ygrid, ...
                D.Angle_deg(di),D.TransectLength_km(di)*1000, ...
                px,py,double(A.transect_spacing_m), ...
                double(A.profile_sampling_m),minimum_segment_m, ...
                length_batch_size,length_check_tolerance,polygons);
        end
        RegionLengths.FYI_m(di)=Lf;
        RegionLengths.SYI_m(di)=Ls;
        fprintf('  FYI %.1f km, SYI %.1f km (%.1f s)\n', ...
            sum(Lf)/1000,sum(Ls)/1000,toc(tLengths));
    end

    for ty=1:2
        take=idx(ice_type(idx)==ty & isfinite(Wmin(idx)));
        allidx=idx(ice_type(idx)==ty);
        row=(is-1)*2+ty;
        if ty==1, tyName='FYI';else,tyName='SYI';end
        if calculate_polygon_lengths
            if ty==1,Lm=sum(RegionLengths.FYI_m(di));
            else,Lm=sum(RegionLengths.SYI_m(di));end
        else
            Lm=NaN;
        end
        summaryRows{row}=stats_row(date,sid,tyName,take,allidx, ...
            H,W0,double(Wmin),Lm,threshold);
        distRows{row}=distribution_row(date,sid,tyName,take, ...
            H,W0,double(Wmin),hist_height_edges, ...
            hist_width_edges,hist_WH_edges);
        fprintf('  %s %d/%d QC, mean W/H %.2f -> %.2f', ...
            tyName,numel(take),numel(allidx), ...
            summaryRows{row}.WHOriginalMean,summaryRows{row}.WHCorrectedMean);
        if isfinite(Lm)
            fprintf(', density %.2f km^-1, spacing %.1f m', ...
                summaryRows{row}.DensityQC_km, ...
                summaryRows{row}.CharacteristicSpacingQC_m);
        end
        fprintf('\n');
        for ih=1:numel(height_edges)-1
            idh=take(H(take)>=height_edges(ih) & ...
                     H(take)<height_edges(ih+1));
            classRow=(is-1)*2*(numel(height_edges)-1)+ ...
                (ty-1)*(numel(height_edges)-1)+ih;
            classRows{classRow}=stats_row(date,sid,tyName,idh, ...
                allidx(H(allidx)>=height_edges(ih) & ...
                       H(allidx)<height_edges(ih+1)), ...
                H,W0,double(Wmin),Lm,threshold);
            classRows{classRow}.HeightClass=string(height_labels{ih});
            classDistRows{classRow}=distribution_row(date,sid,tyName, ...
                idh,H,W0,Wmin,hist_height_edges, ...
                hist_width_edges,hist_WH_edges);
            classDistRows{classRow}.HeightClass=string(height_labels{ih});
        end
    end
    fprintf('  Total time elapsed: %.1f min\n',toc(tAll)/60);
end

RegionalSummary=vertcat(summaryRows{:});
HeightClassSummary=vertcat(classRows{:});
Distributions=vertcat(distRows{:});
HeightClassDistributions=vertcat(classDistRows{:});

% Attach QC flags and both original/corrected morphology to EVERY A1 row.
CorrectedCrossings=C;
CorrectedCrossings.IceType=categorical(ice_type,[1 2],{'FYI','SYI'});
CorrectedCrossings.A1Reproduced=reproduced;
CorrectedCrossings.NValidDirections=nDirs;
CorrectedCrossings.QCPass=isfinite(Wmin);
CorrectedCrossings.WidthMin_m=double(Wmin);
CorrectedCrossings.WHMin=double(Wmin)./H;
CorrectedCrossings.WidthReduction_pct= ...
    100*(1-double(Wmin)./W0);
CorrectedCrossings.WHOriginalRecomputed=W0./H;

% Retain exact A1 directional spacing plus reaggregated corrected widths.
% No change to original detected-crest density or peak-to-peak spacing.
CorrectedDirectionalStats=D;
nDir=height(D);
CorrectedDirectionalStats.NCorrectedQC=zeros(nDir,1);
CorrectedDirectionalStats.WidthMinMean_m=nan(nDir,1);
CorrectedDirectionalStats.WidthMinMedian_m=nan(nDir,1);
CorrectedDirectionalStats.WHMinMean=nan(nDir,1);
CorrectedDirectionalStats.WHMinMedian=nan(nDir,1);
CorrectedDirectionalStats.WidthMinSum_pct=nan(nDir,1);
for j=1:nDir
    cc=scanC==D.ScanIndex(j) & A0==double(D.Angle_deg(j)) & ...
        isfinite(Wmin);
    ids=find(cc);
    CorrectedDirectionalStats.NCorrectedQC(j)=numel(ids);
    if isempty(ids),continue;end
    CorrectedDirectionalStats.WidthMinMean_m(j)=mean(Wmin(ids));
    CorrectedDirectionalStats.WidthMinMedian_m(j)=median(Wmin(ids));
    CorrectedDirectionalStats.WHMinMean(j)=mean(Wmin(ids)./H(ids));
    CorrectedDirectionalStats.WHMinMedian(j)=median(Wmin(ids)./H(ids));
    if isfinite(D.TransectLength_km(j)) && D.TransectLength_km(j)>0
        CorrectedDirectionalStats.WidthMinSum_pct(j)= ...
            100*sum(Wmin(ids))/(1000*D.TransectLength_km(j));
    end
end
DirectionalStatsA1=D;
ScanSummaryA1=S;
Settings=struct();
Settings.method='Shortest valid same-crest sail width across 12 directions plus original A1 width';
Settings.version='A11 1.3 (full-scan modes, same A13 polygons)';
Settings.modal_reference='Whole-scan ALS modal freeboard (saved)';
Settings.full_scan_mode_source=whole_mode_file;
Settings.FullScanModeSettings=mode_provenance;
Settings.input_A1=a1_file;
Settings.input_SYI_mask=mask_file;
Settings.input_QC_masks=qc_mask_file;
Settings.QCMasks=QCMasks;
Settings.input_ALS_folder=als_dir;
Settings.date=dates;
Settings.scan_indices=scan_indices;
Settings.angles_deg=angles_deg;
Settings.width_offset_m=width_offset;
Settings.width_limits_m=width_limits_m;
Settings.profile_half_length_m=profile_half_length_m;
Settings.profile_step_m=profile_step_m;
Settings.tile_size_m=tile_size_m;
Settings.min_valid_directions=min_valid_directions;
Settings.original_reproduction_abs_m=original_reproduction_abs_m;
Settings.original_reproduction_frac=original_reproduction_frac;
Settings.height_edges_m=height_edges;
Settings.height_labels={height_labels};
Settings.hist_height_edges_m=hist_height_edges;
Settings.hist_width_edges_m=hist_width_edges;
Settings.hist_WH_edges=hist_WH_edges;
Settings.polygon_x=px;
Settings.polygon_y=py;
Settings.calculate_polygon_lengths=calculate_polygon_lengths;
Settings.transect_spacing_m=double(A.transect_spacing_m);
Settings.transect_sample_m=double(A.profile_sampling_m);
Settings.min_valid_segment_m=minimum_segment_m;
Settings.spacing_note=['Region-specific characteristic spacing = valid original ', ...
    'A1 sampled transect length divided by accepted A1 crossing count ', ...
    '(or QC count in CharacteristicSpacingQC_m). Original whole-map ', ...
    'peak-to-peak and detected spacing are preserved in DirectionalStatsA1.'];
Settings.population_note=['Crossings from different directions may represent ', ...
    'the same physical sail. No ridge deduplication or new detection.'];
Settings.coverage_note='Width sum / valid length is a crossing-based proxy, NOT merged sail coverage.';
LengthCacheSettings=length_settings;

fprintf('\nSaving complete output MAT (may take some time)...\n');
tSave=tic;
save(output_mat,'QCMasks','CorrectedCrossings','RegionalSummary', ...
    'HeightClassSummary','Distributions','HeightClassDistributions', ...
    'RegionLengths','CorrectedDirectionalStats', ...
    'DirectionalStatsA1','ScanSummaryA1','Settings', ...
    'LengthCacheSettings','-v7.3');
fprintf('Saved %s (%.1f s)\n',output_mat,toc(tSave));

% Intermediate regional summary figure omitted; Fig. 6 is plotted separately.
fprintf('ALL DONE: %d surveys, %d A1 crossing records, elapsed %.1f min.\n', ...
    nScan,nC,toc(tAll)/60);
fprintf('QC passing: %d (%.1f%%). No corrections greater than A1 width.\n', ...
    nnz(CorrectedCrossings.QCPass),100*mean(CorrectedCrossings.QCPass));
fprintf('Crossing populations are NOT independent ridges.\n');

% ============================== FUNCTIONS ================================
function widths=scalar_directional_widths(F,x,y,dx,dy,q,ic,level,wlimits)
    widths=nan(numel(x),size(dx,1));
    for k=1:numel(x)
        z=F(y(k)+dy,x(k)+dx);
        for aa=1:size(dx,1)
            widths(k,aa)=width_from_crest(z(aa,:),q,ic,level,wlimits);
        end
    end
end

function w=width_from_crest(z,q,ic,level,wlimits)
    w=NaN;
    if ~isfinite(z(ic))||z(ic)<=level,return;end
    il=ic;
    while il>1&&isfinite(z(il-1))&&z(il-1)>level
        il=il-1;
    end
    if il<=1||~isfinite(z(il-1))||~isfinite(z(il))||z(il-1)>level
        return
    end
    ir=ic;
    while ir<numel(z)&&isfinite(z(ir+1))&&z(ir+1)>level
        ir=ir+1;
    end
    if ir>=numel(z)||~isfinite(z(ir+1))||~isfinite(z(ir))|| ...
            z(ir+1)>level,return;end
    dl=z(il)-z(il-1);dr=z(ir+1)-z(ir);
    if dl<=0||dr>=0,return;end
    left=q(il-1)+(level-z(il-1))*(q(il)-q(il-1))/dl;
    right=q(ir)+(level-z(ir))*(q(ir+1)-q(ir))/dr;
    ww=right-left;
    if isfinite(ww)&&ww>=wlimits(1)&&ww<=wlimits(2)
        w=ww;
    end
end

function T=stats_row(date,scan,ty,idx,allidx,H,W0,Wmin,Lm,level)
    % Single row as table, with paired original/minimum data on SAME QC
    % population. No valid crossings -> NaN for non-count statistics.
    n=numel(idx);na=numel(allidx);
    w0=W0(idx);w1=Wmin(idx);h=H(idx);
    wh0=w0./h;wh1=w1./h;
    densityAll=NaN;densityQC=NaN;spaceAll=NaN;spaceQC=NaN;
    coverOld=NaN;coverNew=NaN;
    if isfinite(Lm)&&Lm>0
        densityAll=1000*na/Lm;densityQC=1000*n/Lm;
        if na>0,spaceAll=Lm/na;end
        if n>0,spaceQC=Lm/n;end
        coverOld=100*sum(w0)/Lm;
        coverNew=100*sum(w1)/Lm;
    end
    T=table(date,scan,string(ty),level,Lm/1000,na,n, ...
        100*n/max(na,1),densityAll,densityQC,spaceAll,spaceQC, ...
        coverOld,coverNew, ...
        avg(h),med(h),pt(h,10),pt(h,90),pt(h,95), ...
        avg(w0),med(w0),pt(w0,10),pt(w0,90),pt(w0,95), ...
        avg(w1),med(w1),pt(w1,10),pt(w1,90),pt(w1,95), ...
        avg(wh0),med(wh0),pt(wh0,10),pt(wh0,90),pt(wh0,95), ...
        avg(wh1),med(wh1),pt(wh1,10),pt(wh1,90),pt(wh1,95), ...
        100*avg(wh0>=10),100*avg(wh1>=10), ...
        100*avg(wh0>=15),100*avg(wh1>=15), ...
        100*med(1-w1./w0), ...
        'VariableNames',{ ...
        'Date','ScanIndex','IceType','WidthThreshold_m', ...
        'ValidTransect_km','NAllCrossings','NQC','QCPercent', ...
        'DensityAllCrossings_km','DensityQC_km', ...
        'CharacteristicSpacingAll_m','CharacteristicSpacingQC_m', ...
        'WidthSumOriginal_pct','WidthSumCorrected_pct', ...
        'HeightMean_m','HeightMedian_m','HeightP10_m','HeightP90_m','HeightP95_m', ...
        'WidthOriginalMean_m','WidthOriginalMedian_m', ...
        'WidthOriginalP10_m','WidthOriginalP90_m','WidthOriginalP95_m', ...
        'WidthCorrectedMean_m','WidthCorrectedMedian_m', ...
        'WidthCorrectedP10_m','WidthCorrectedP90_m','WidthCorrectedP95_m', ...
        'WHOriginalMean','WHOriginalMedian','WHOriginalP10','WHOriginalP90','WHOriginalP95', ...
        'WHCorrectedMean','WHCorrectedMedian','WHCorrectedP10','WHCorrectedP90','WHCorrectedP95', ...
        'WHOriginalGE10_pct','WHCorrectedGE10_pct', ...
        'WHOriginalGE15_pct','WHCorrectedGE15_pct', ...
        'WidthReductionMedian_pct'});
end
function a=avg(x)
    if isempty(x),a=NaN;else,a=mean(x);end
end
function a=med(x)
    if isempty(x),a=NaN;else,a=median(x);end
end
function a=pt(x,p)
    if isempty(x),a=NaN;else,a=prctile(x,p);end
end
function T=distribution_row(date,scan,ty,idx,H,W0,Wmin,hEdges,wEdges,qEdges)
    h=H(idx);old=W0(idx);new=Wmin(idx);
    T=table(date,scan,string(ty), ...
        {histcounts(h,hEdges)}, ...
        {histcounts(old,wEdges)}, ...
        {histcounts(new,wEdges)}, ...
        {histcounts(old./h,qEdges)}, ...
        {histcounts(new./h,qEdges)}, ...
        'VariableNames',{'Date','ScanIndex','IceType', ...
        'HeightCounts','WidthOriginalCounts','WidthCorrectedCounts', ...
        'WHOriginalCounts','WHCorrectedCounts'});
end

function [Lf,Ls]=regional_valid_lengths(fname,x,y,angles,original_m, ...
    px,py,spacing,step,minSegment,batchSize,tolerance,polygons)
    % Rebuild A1's EXACT valid sampled length by angle from finite segments,
    % then divide each finite segment at all crossings of the SYI polygon.
    % Polygon clipping is analytically exact for piecewise-linear edges.
    G=load(fname,'Zaligned');
    Z=G.Zaligned;
    clear G
    % These same masked pixels were excluded from A1 transect lengths.
    % Applying them here ensures the rebuilt lengths match masked A1.
    if ~isempty(polygons)
        Z=apply_qc_polygons(Z,x,y,polygons);
    end
    if x(1)>x(end),x=fliplr(x);Z=fliplr(Z);end
    if y(1)>y(end),y=fliplr(y);Z=flipud(Z);end
    assert(size(Z,1)==numel(y)&&size(Z,2)==numel(x), ...
        'ALS Zaligned dimensions do not match x/y axes.');
    F=griddedInterpolant({y,x},Z,'linear','none');
    clear Z
    xc=[min(x) max(x) max(x) min(x)];
    yc=[min(y) min(y) max(y) max(y)];
    n=numel(angles);Lf=zeros(n,1);Ls=zeros(n,1);
    for aa=1:n
        th=deg2rad(angles(aa));ct=cos(th);st=sin(th);
        uc=ct*xc+st*yc;vc=-st*xc+ct*yc;
        u=min(uc):step:max(uc);
        vv=min(vc):spacing:max(vc);
        % Force a consistent column shape for EVERY polygon edge.
        % MATLAB implicit expansion between a row and a column can turn
        % edge tests into a matrix (or cause incompatible-size errors).
        pu=ct*px(:)+st*py(:);
        pv=-st*px(:)+ct*py(:);
        edge_u0=pu(1:end-1);
        edge_u1=pu(2:end);
        edge_v0=pv(1:end-1);
        edge_v1=pv(2:end);
        edge_vmin=min(edge_v0,edge_v1);
        edge_vmax=max(edge_v0,edge_v1);
        edge_dv=edge_v1-edge_v0;
        vLow=min(pv);vHigh=max(pv);
        lf=0;ls=0;
        for i0=1:batchSize:numel(vv)
            i1=min(i0+batchSize-1,numel(vv));
            v=vv(i0:i1)';
            Xq=ct.*u-st.*v;
            Yq=st.*u+ct.*v;
            if abs(ct)<1e-10
                profiles=F(Yq',Xq')';
            else
                profiles=F(Yq,Xq);
            end
            clear Xq Yq
            for k=1:size(profiles,1)
                good=find(isfinite(profiles(k,:)));
                if numel(good)<5,continue;end
                cuts=[1 find(diff(good)>1)+1 numel(good)+1];
                v0=v(k);
                % Polygon intersections in line coordinates; computed once
                % per transect, regardless of how many valid ALS segments.
                if v0>=vLow && v0<=vHigh
                    % The half-open interval avoids double-counting an
                    % intersection exactly at a polygon vertex.
                    hit=(v0>=edge_vmin) & (v0<edge_vmax) & (edge_dv~=0);
                    uHits=edge_u0(hit) + ...
                        (v0-edge_v0(hit)).*(edge_u1(hit)-edge_u0(hit))./edge_dv(hit);
                    uHits=sort(uHits(:));
                    if mod(numel(uHits),2)~=0
                        error(['Odd number of SYI polygon intersections ', ...
                            'at scan angle %.0f deg, transect v=%.3f m.'], ...
                            angles(aa),v0);
                    end
                    low=uHits(1:2:end);
                    high=uHits(2:2:end);
                else
                    low=zeros(0,1);high=zeros(0,1);
                end
                for j=1:numel(cuts)-1
                    iStart=good(cuts(j));
                    iEnd=good(cuts(j+1)-1);
                    if iEnd-iStart<4,continue;end
                    u0=u(iStart);u1=u(iEnd);seg=u1-u0;
                    if seg<minSegment,continue;end
                    syiLen=sum(max(0,min(u1,high)-max(u0,low)));
                    syiLen=min(seg,max(0,syiLen));
                    ls=ls+syiLen;lf=lf+(seg-syiLen);
                end
            end
        end
        Lf(aa)=lf;Ls(aa)=ls;
        rebuilt=lf+ls;
        err=abs(rebuilt-original_m(aa))/max(original_m(aa),1);
        if ~isfinite(err)||err>tolerance
            error(['Polygon length partition vs A1 differs for angle %.0f: ', ...
                'reconstructed %.2f km, A1 %.2f km, discrepancy %.3f%%.'], ...
                angles(aa),rebuilt/1000,original_m(aa)/1000,100*err);
        end
    end
    clear F
end


function Z=apply_qc_polygons(Z,x,y,polygons)
    % Match the masked A1 rasterization: test ALS grid-point centres with
    % inpolygon, using bounded row blocks to avoid large temporary arrays.
    % Z coordinates are rows=y and columns=x, which may be descending.
    assert(size(Z,1)==numel(y) && size(Z,2)==numel(x), ...
        'QC masking: ALS tile dimensions do not match coordinate axes.');
    for ip=1:numel(polygons)
        P=double(polygons{ip});
        assert(size(P,2)==2 && size(P,1)>=3 && ...
            all(isfinite(P(:))), ...
            'Invalid A13 QC exclusion polygon %d.',ip);
        ix=find(x>=min(P(:,1)) & x<=max(P(:,1)));
        iy=find(y>=min(P(:,2)) & y<=max(P(:,2)));
        if isempty(ix)||isempty(iy),continue;end
        for i0=1:256:numel(iy)
            rr=iy(i0:min(i0+255,numel(iy)));
            [XX,YY]=meshgrid(x(ix),y(rr));
            inside=inpolygon(XX,YY,P(:,1),P(:,2));
            if any(inside(:))
                block=Z(rr,ix);
                block(inside)=NaN;
                Z(rr,ix)=block;
            end
        end
    end
end
