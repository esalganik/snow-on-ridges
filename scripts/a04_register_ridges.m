
% =========================================================
% A04 - REPRODUCE ALL 43 RIDGE REGISTRATIONS
%
% Inputs:
%   inputs/ridge_manual_inputs.mat
%   processed/ALS_large_colocated/ALS_colocated_*.mat
%
% Outputs:
%   processed/ridges/R1_final_colocation.mat ... R43
%
% Registration:
%   initial       - fixed initial reference
%   previous_good - most recent scan passing registration QC
%
% =========================================================

clear;
tic

% =========================================================
% PATHS
% =========================================================

projectDir = ...
    fileparts(fileparts(mfilename('fullpath')));

inputFile = fullfile(projectDir, ...
    'inputs','ridge_manual_inputs.mat');

alsDir = fullfile(projectDir, ...
    'processed','ALS_large_colocated');

outputDir = fullfile(projectDir, ...
    'processed','ridges');

if ~isfolder(outputDir)
    mkdir(outputDir);
end

assert(isfile(inputFile), ...
    'Missing manual inputs: %s',inputFile);

assert(isfolder(alsDir), ...
    'A03 ALS maps not found.');

S = load(inputFile,'Ridges');
Ridges = S.Ridges;

assert(numel(Ridges)==43, ...
    'Expected 43 ridge input records.');

% =========================================================
% SETTINGS
% =========================================================

ridgeSelection = 1:43;



nRidges = numel(ridgeSelection);

status = strings(nRidges,1);
% Small, run-local cache. No full ALS maps retained in RAM.
gridCache = containers.Map('KeyType','char','ValueType','any');

fprintf('\n====================================================\n');
fprintf('A04 - REPRODUCE RIDGE REGISTRATIONS\n');
fprintf('====================================================\n');
fprintf('Ridges: %d\n',nRidges);
fprintf('Input:  %s\n',inputFile);
fprintf('ALS:    %s\n',alsDir);
fprintf('Output: %s\n\n',outputDir);

% =========================================================
% RIDGE LOOP
% =========================================================

for ir = 1:nRidges

    tRidge = tic;

    rid = ridgeSelection(ir);
    R = Ridges(rid);

    ridge_id = R.ridge_id;

    fprintf('\n====================================================\n');
    fprintf('%s (%d/%d)\n',ridge_id,ir,nRidges);
    fprintf('====================================================\n');

    try

        % =================================================
        % INPUTS
        % =================================================

        assert(strcmp(R.status,'COMPLETE'), ...
            'A00 input record is incomplete.');

        ridge_anchor_points = R.ridge_anchor_points;
        scan_times = R.scan_times;
        files = R.files;
        first_ridge_scan = R.first_ridge_scan;

        P = R.registration_settings;

        ridge_corr_x_limits = P.ridge_corr_x_limits;
        ridge_corr_y_limits = P.ridge_corr_y_limits;

        work_radius_x_m = P.work_radius_x_m;
        work_radius_y_m = P.work_radius_y_m;

        coarse_angles = P.coarse_angles;
        fine_angle_range = P.fine_angle_range;
        fine_angle_step = P.fine_angle_step;

        max_shift_m = P.max_shift_m;

        min_valid_fraction = P.min_valid_fraction;
        min_corr_for_analysis = P.min_corr_for_analysis;

        reference_mode = char(P.reference_mode);

        assert(ismember(reference_mode, ...
            {'initial','previous_good'}), ...
            'Unknown reference mode.');

        N = numel(files);
        ref_idx = first_ridge_scan;

        assert(isequal(size(ridge_anchor_points),[N 2]), ...
            'Invalid ridge anchor array.');

        fprintf('Reference scan: %d\n',ref_idx);
        fprintf('Reference mode: %s\n',reference_mode);
        fprintf('Working patch: %.0f x %.0f m\n', ...
            2*work_radius_x_m,2*work_radius_y_m);
        fprintf('ROI x: [%g %g] m\n',ridge_corr_x_limits);
        fprintf('ROI y: [%g %g] m\n',ridge_corr_y_limits);

        % =================================================
        % REFERENCE GRID
        % =================================================

        refFile = fullfile(alsDir,files(ref_idx).name);

        assert(isfile(refFile), ...
            'Reference ALS map missing: %s',refFile);

        Mref = matfile(refFile);

        [x_ref,y_ref] = read_grid_cached(Mref,refFile,gridCache);

        dx = abs(x_ref(2)-x_ref(1));
        dy = abs(y_ref(2)-y_ref(1));

        work_radius_x = round(work_radius_x_m/dx);
        work_radius_y = round(work_radius_y_m/dy);

        max_shift_x_px = round(max_shift_m/dx);
        max_shift_y_px = round(max_shift_m/dy);

        x_ridge = (-work_radius_x:work_radius_x)*dx;
        y_ridge = (-work_radius_y:work_radius_y)*dy;

        ix_corr = find( ...
            x_ridge>=ridge_corr_x_limits(1) & ...
            x_ridge<=ridge_corr_x_limits(2));

        iy_corr = find( ...
            y_ridge>=ridge_corr_y_limits(1) & ...
            y_ridge<=ridge_corr_y_limits(2));

        assert(~isempty(ix_corr) && ~isempty(iy_corr), ...
            'Correlation ROI outside working patch.');

        ny = numel(y_ridge);
        nx = numel(x_ridge);

        % =================================================
        % EXTRACT ALL ANCHOR-CENTRED PATCHES
        % =================================================

        tExtract=tic;
        Zwork = cell(N,1);
        valid_work = cell(N,1);

        for k = first_ridge_scan:N

            if ~all(isfinite(ridge_anchor_points(k,:)))
                continue
            end

            filePath = fullfile(alsDir,files(k).name);

            assert(isfile(filePath), ...
                'A03 map missing: %s',filePath);

            M = matfile(filePath);

            [x,y] = read_grid_cached(M,filePath,gridCache);

            [~,ix_anchor] = min( ...
                abs(x-ridge_anchor_points(k,1)));

            [~,iy_anchor] = min( ...
                abs(y-ridge_anchor_points(k,2)));

            ix1 = ix_anchor-work_radius_x;
            ix2 = ix_anchor+work_radius_x;

            iy1 = iy_anchor-work_radius_y;
            iy2 = iy_anchor+work_radius_y;

            if ix1<1 || ix2>numel(x) || ...
               iy1<1 || iy2>numel(y)

                fprintf('  %s: outside ALS map, skipped\n', ...
                    datestr(scan_times(k),'yyyy-mm-dd'));
                continue
            end

            Z = M.Zaligned(iy1:iy2,ix1:ix2);

            if ~any(isfinite(Z(:)))

                fprintf('  %s: no finite data, skipped\n', ...
                    datestr(scan_times(k),'yyyy-mm-dd'));
                continue
            end

            Zwork{k} = Z;
            valid_work{k} = isfinite(Z);

        end

        assert(~isempty(Zwork{ref_idx}), ...
            'Initial reference patch unavailable.');
        extractSeconds=toc(tExtract);

        % =================================================
        % ALLOCATE REGISTRATION RESULTS
        % =================================================

        ridge_rot = nan(N,1);
        ridge_shift = nan(N,2);
        ridge_corr = nan(N,1);

        ridge_reference_idx = nan(N,1);

        registration_valid_fraction = nan(N,1);
        registration_good = false(N,1);

        Zaligned_temp = cell(N,1);

        % Initial reference
        ridge_rot(ref_idx) = 0;
        ridge_shift(ref_idx,:) = [0 0];
        ridge_corr(ref_idx) = 1;
        ridge_reference_idx(ref_idx) = ref_idx;

        Zaligned_temp{ref_idx} = Zwork{ref_idx};

        initialValid = valid_work{ref_idx};
        initialROI = initialValid(iy_corr,ix_corr);

        registration_valid_fraction(ref_idx) = ...
            nnz(initialROI)/numel(initialROI);

        registration_good(ref_idx) = ...
            registration_valid_fraction(ref_idx) >= ...
            min_valid_fraction;

        if strcmp(reference_mode,'previous_good') && ...
                ~registration_good(ref_idx)

            error('Initial reference fails coverage QC.');

        end

        last_good_idx = ref_idx;
        searchSeconds=0; transformSeconds=0;
        cachedRefIdx=NaN; Zref_corr=[];

        % =================================================
        % REGISTER SURVEYS
        % =================================================

        for k = first_ridge_scan:N

            if k==ref_idx || isempty(Zwork{k})
                continue
            end

            if strcmp(reference_mode,'initial')

                current_ref_idx = ref_idx;

            else

                current_ref_idx = last_good_idx;

            end

            ridge_reference_idx(k) = current_ref_idx;

            % Reference already aligned to common grid.
            % The reference changes only after successful registration in
            % previous_good mode; initial mode uses the same ROI throughout.
            if current_ref_idx~=cachedRefIdx
                Zref_full = Zaligned_temp{current_ref_idx};
                Zref_temp = replace_nans_with_median(Zref_full);
                Zref_corr = Zref_temp(iy_corr,ix_corr);
                cachedRefIdx=current_ref_idx;
                clear Zref_full Zref_temp
            end

            Zmoving_full = ...
                replace_nans_with_median(Zwork{k});

            tSearch=tic;
            [best_c,best_a,best_s]=search_ridge_angles(Zmoving_full,Zref_corr, ...
                iy_corr,ix_corr,coarse_angles,fine_angle_range,fine_angle_step, ...
                max_shift_x_px,max_shift_y_px);
            searchSeconds=searchSeconds+toc(tSearch);
            if ~isfinite(best_a)
                fprintf('  %s: no correlation solution\n', ...
                    datestr(scan_times(k),'yyyy-mm-dd'));
                continue
            end

            ridge_rot(k) = best_a;
            ridge_shift(k,:) = best_s;
            ridge_corr(k) = best_c;

            % ---------------------------------------------
            % APPLY TRANSFORMATION
            % ---------------------------------------------

            tTransform=tic;
            [Zfinal,valid_final] = ...
                apply_ridge_transform( ...
                Zwork{k},ridge_rot(k),ridge_shift(k,:),Zmoving_full);

            transformSeconds=transformSeconds+toc(tTransform);
            Zaligned_temp{k} = Zfinal;

            % ---------------------------------------------
            % QUALITY CONTROL
            % ---------------------------------------------

            validROI = valid_final(iy_corr,ix_corr);

            registration_valid_fraction(k) = ...
                nnz(validROI)/numel(validROI);

            registration_good(k) = ...
                registration_valid_fraction(k) >= ...
                min_valid_fraction && ...
                ridge_corr(k) >= min_corr_for_analysis;

            if strcmp(reference_mode,'previous_good') && ...
                    registration_good(k)

                last_good_idx = k;

            end

            fprintf(['  %s ref=%2d rot=%+6.2f ' ...
                'shift=[%+4d %+4d] ' ...
                'corr=%.4f valid=%.1f%% use=%d\n'], ...
                datestr(scan_times(k),'yyyy-mm-dd'), ...
                current_ref_idx, ...
                best_a,best_s(1),best_s(2),best_c, ...
                100*registration_valid_fraction(k), ...
                registration_good(k));

        end

        % =================================================
        % FINAL ALIGNED ARRAY
        % =================================================

        Zridge_aligned = nan(ny,nx,N);

        for k = first_ridge_scan:N

            if ~isempty(Zaligned_temp{k})
                Zridge_aligned(:,:,k) = ...
                    Zaligned_temp{k};
            end

        end

        clear Zwork valid_work Zaligned_temp

        % =================================================
        % FINAL ANALYSIS QC
        % =================================================

        valid_fraction = nan(N,1);
        nan_fraction = nan(N,1);
        use_for_analysis = false(N,1);

        for k = first_ridge_scan:N

    Zk = Zridge_aligned(:,:,k);

    % Match the original A4:
    % skip only completely empty registered maps
    if all(isnan(Zk(:)))
        continue
    end

    Zroi = Zk(iy_corr,ix_corr);

    valid_fraction(k) = ...
        nnz(isfinite(Zroi))/numel(Zroi);

    nan_fraction(k) = ...
        1-valid_fraction(k);

    use_for_analysis(k) = ...
        valid_fraction(k)>=min_valid_fraction && ...
        ridge_corr(k)>=min_corr_for_analysis;

end

        % =================================================
        % SAVE REPRODUCED RESULTS
        % =================================================

        outputFile = fullfile(outputDir, ...
            sprintf('%s_final_colocation.mat',ridge_id));

        tSave=tic;
        save(outputFile, ...
            'ridge_id', ...
            'x_ridge','y_ridge','Zridge_aligned', ...
            'scan_times','ridge_anchor_points', ...
            'ridge_rot','ridge_shift','ridge_corr', ...
            'ridge_reference_idx', ...
            'registration_valid_fraction', ...
            'registration_good', ...
            'reference_mode', ...
            'valid_fraction','nan_fraction', ...
            'use_for_analysis', ...
            'min_valid_fraction', ...
            'min_corr_for_analysis', ...
            'ridge_corr_x_limits', ...
            'ridge_corr_y_limits', ...
            'work_radius_x_m', ...
            'work_radius_y_m', ...
            'max_shift_m', ...
            'max_shift_x_px','max_shift_y_px', ...
            'ref_idx','first_ridge_scan', ...
            'coarse_angles', ...
            'fine_angle_range','fine_angle_step', ...
            'dx','dy','-v7.3');

        saveSeconds=toc(tSave);
        clear Zridge_aligned

        status(ir) = "GENERATED";
        fprintf('  Saved: %s\n',outputFile);
        fprintf('  Phases: extraction %.1f s, search %.1f s, transform %.1f s, save %.1f s\n', ...
            extractSeconds,searchSeconds,transformSeconds,saveSeconds);
        fprintf('  Runtime: %.1f s\n',toc(tRidge));

    catch ME

        status(ir) = "ERROR";

        fprintf('  ERROR: %s\n',ME.message);

    end

end

% =========================================================
% A04 - PROCESSING SUMMARY
% =========================================================

fprintf('\n====================================================\n');
fprintf('A04 - PROCESSING SUMMARY\n');
fprintf('====================================================\n');
fprintf('Ridges requested:    %d\n',nRidges);
fprintf('Ridges generated:    %d\n',nnz(status=="GENERATED"));
fprintf('Processing errors:   %d\n',nnz(status=="ERROR"));
if any(status=="ERROR")
    fprintf('Ridges with errors: ');
    fprintf('R%d ',ridgeSelection(status=="ERROR"));
    fprintf('\n');
    error('ridge:RegistrationFailed','One or more A04 registrations failed; see ridge errors above.');
end
fprintf('\nOutput directory:\n%s\n',outputDir);
toc

% =========================================================
% LOCAL FUNCTION: MEDIAN NaN FILL
% =========================================================

function B = replace_nans_with_median(A)

    good = isfinite(A);
    if all(good(:))
        B = A;
        return
    end

    if ~any(good(:))
        error('Patch contains no finite data.');
    end

    med = median(A(good));

    B = A;
    B(~good) = med;

end

% =========================================================
% LOCAL FUNCTION: ROTATION + TRANSLATION
% =========================================================

function [Zfinal,valid_final] = ...
    apply_ridge_transform(Z,rotation,shift,Ztemp)

    valid = isfinite(Z);

    Zrot = imrotate( ...
        Ztemp,rotation,'bicubic','crop');

    valid_rot = imrotate( ...
        double(valid),rotation,'nearest','crop');

    valid_rot = valid_rot>0.5;

    Zfinal = imtranslate( ...
        Zrot,shift,'FillValues',NaN);

    valid_final = imtranslate( ...
        double(valid_rot),shift,'FillValues',0);

    valid_final = valid_final>0.5;

    Zfinal(~valid_final) = NaN;

end

% =========================================================
% LOCAL FUNCTION: LIMITED CROSS-CORRELATION
% =========================================================

function [cmax,shift] = ...
    best_limited_correlation_xy( ...
    C,template_size,max_shift_x,max_shift_y)

    x0 = template_size(2);
    y0 = template_size(1);

    x1 = max(1,x0-max_shift_x);
    x2 = min(size(C,2),x0+max_shift_x);

    y1 = max(1,y0-max_shift_y);
    y2 = min(size(C,1),y0+max_shift_y);

    Csmall = C(y1:y2,x1:x2);

    [cmax,imax] = max(Csmall(:));

    [iy,ix] = ind2sub(size(Csmall),imax);

    xpeak = x1+ix-1;
    ypeak = y1+iy-1;

    shift = [xpeak-x0,ypeak-y0];

end

function [best_c,best_a,best_s]=search_ridge_angles(Zmoving_full,Zref_corr, ...
    iy_corr,ix_corr,coarse_angles,fine_angle_range,fine_angle_step, ...
    max_shift_x_px,max_shift_y_px)
            best_c = -Inf;
            best_a = NaN;
            best_s = [NaN NaN];

            % ---------------------------------------------
            % COARSE ROTATION SEARCH
            % ---------------------------------------------

            for ang = coarse_angles

                Zrot_full = imrotate( ...
                    Zmoving_full,ang,'bicubic','crop');

                Zmoving_corr = ...
                    Zrot_full(iy_corr,ix_corr);

                Zmoving_corr = ...
                    replace_nans_with_median(Zmoving_corr);

                Ccorr = normxcorr2( ...
                    Zmoving_corr,Zref_corr);

                [cmax,shift] = ...
                    best_limited_correlation_xy( ...
                    Ccorr,size(Zmoving_corr), ...
                    max_shift_x_px,max_shift_y_px);

                if isfinite(cmax) && cmax>best_c

                    best_c = cmax;
                    best_a = ang;
                    best_s = shift;

                end

            end

            if ~isfinite(best_a), return; end
            % ---------------------------------------------
            % FINE ROTATION SEARCH
            % ---------------------------------------------

            fine_angles = ...
                best_a-fine_angle_range : ...
                fine_angle_step : ...
                best_a+fine_angle_range;

            for ang = fine_angles

                % An identical angle already evaluated in the coarse pass
                % cannot improve the strict > maximum comparison.
                if any(ang==coarse_angles), continue; end

                Zrot_full = imrotate( ...
                    Zmoving_full,ang,'bicubic','crop');

                Zmoving_corr = ...
                    Zrot_full(iy_corr,ix_corr);

                Zmoving_corr = ...
                    replace_nans_with_median(Zmoving_corr);

                Ccorr = normxcorr2( ...
                    Zmoving_corr,Zref_corr);

                [cmax,shift] = ...
                    best_limited_correlation_xy( ...
                    Ccorr,size(Zmoving_corr), ...
                    max_shift_x_px,max_shift_y_px);

                if isfinite(cmax) && cmax>best_c

                    best_c = cmax;
                    best_a = ang;
                    best_s = shift;

                end

            end

end

% Cache coordinate vectors only, keyed by file path within this execution.
function [x,y] = read_grid_cached(M,filePath,gridCache)
    if isKey(gridCache,filePath)
        G = gridCache(filePath);
        x = G.x; y = G.y;
    else
        x = M.x_common; y = M.y_common;
        gridCache(filePath) = struct('x',x,'y',y);
    end
end
