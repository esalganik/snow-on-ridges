
clear; clc;

% =========================================================
% POTENTIAL SNOW STORAGE IN RIDGE-SAIL VOIDS
% Observed minimum-direction ALS profiles for 43 ridges
% =========================================================

root = fileparts(fileparts(mfilename('fullpath')));
processed = fullfile(root, 'processed');

A = load(fullfile(processed, 'ridge_width_corrected.mat'), ...
    'CorrectedObservations');

T = A.CorrectedObservations;
T = T(T.AgeDays == 0 & T.QCpass, :);
T = sortrows(T, 'RidgeID');

assert(height(T) == 43 && ...
    numel(unique(T.RidgeID)) == 43, ...
    'Expected 43 initial QC-passing ridge observations.');

% Exact A10 directional settings
angles = 0:15:165;
q = -65:0.5:65;
ic = (numel(q)+1)/2;

ang = deg2rad(angles(:));
dx = cos(ang)*q;
dy = sin(ang)*q;

widthLimits = [1 60];
edgeOffset = 0.45;
alongStep = 2;
minDirections = 6;
minSectionFraction = 0.50;

% Snow-budget comparison
windowWidth = 30;          % m
snowAccumulation = 19;     % cm
porosity = [0.17 0.20 0.23];

n = height(T);

% Columns: total above sea level, above modal freeboard,
% above sail-edge threshold
ridgeAreas = nan(n,3);
ridgeWidths = nan(n,1);
sectionCounts = zeros(n,1);

fprintf('\nRECONSTRUCTING INITIAL SAIL CROSS-SECTIONS\n');
fprintf('============================================\n');
fprintf('Ridge   Sections   Width A10   Width check   Area above mode\n');

for i = 1:n

    rid = double(T.RidgeID(i));
    k = double(T.ScanIndex(i));

    statsFile = fullfile(processed, 'ridge_statistics', ...
        sprintf('R%d_statistics.mat', rid));

    gridFile = fullfile(processed, 'ridges', ...
        sprintf('R%d_final_colocation.mat', rid));

    assert(isfile(statsFile) && isfile(gridFile), ...
        'Missing processed data for R%d.', rid);

    S = load(statsFile, ...
        'centered_profiles', ...
        'crest_y', ...
        'ridge_orientation', ...
        'analysis_x_limits', ...
        'analysis_y_limits', ...
        'profile_limits', ...
        'modal_freeboard');

    % A04 saves its large grids in v7.3 format.
    % Read only the required initial scan.
    C = load(gridFile, 'x_ridge', 'y_ridge', 'Zridge_aligned');
    xx = double(C.x_ridge(:));
    yy = double(C.y_ridge(:));
    Z = double(C.Zridge_aligned(:,:,k));

    if xx(1) > xx(end)
        xx = flipud(xx);
        Z = fliplr(Z);
    end

    if yy(1) > yy(end)
        yy = flipud(yy);
        Z = flipud(Z);
    end

    assert(isequal(size(Z), [numel(yy), numel(xx)]), ...
        'Grid dimensions differ for R%d.', rid);

    % Reproduce A10's along-ridge coordinates
    if strcmpi(S.ridge_orientation, 'horizontal')

        a = xx(xx >= S.analysis_x_limits(1) & ...
               xx <= S.analysis_x_limits(2));
        originalAngle = 90;

    elseif strcmpi(S.ridge_orientation, 'vertical')

        a = yy(yy >= S.analysis_y_limits(1) & ...
               yy <= S.analysis_y_limits(2));
        originalAngle = 0;

    else
        error('Unknown ridge orientation for R%d.', rid);
    end

    a = a(:);
    assert(numel(a) == size(S.crest_y,1), ...
        'Crest geometry mismatch for R%d.', rid);

    stride = max(1, round(alongStep / ...
        median(abs(diff(a)), 'omitnan')));

    sampleIndex = (1:stride:numel(a))';

    P = double(S.centered_profiles{k});

    assert(size(P,1) == numel(a), ...
        'Profile row count mismatch for R%d.', rid);

    xprof = linspace(S.profile_limits(1), ...
        S.profile_limits(2), size(P,2));

    [~, ic0] = min(abs(xprof));
    [~, originalIndex] = min(abs(angles-originalAngle));

    mode = double(S.modal_freeboard(k));
    level = mode + edgeOffset;

    crestAcross = double(S.crest_y(:,k));

    if originalAngle == 90
        cx = a;
        cy = crestAcross;
    else
        cx = crestAcross;
        cy = a;
    end

    kk = sampleIndex(isfinite(cx(sampleIndex)) & ...
                     isfinite(cy(sampleIndex)));

    % Original-axis width and profile area
    w0 = nan(numel(kk),1);
    area0 = nan(numel(kk),3);

    for j = 1:numel(kk)

        [w0(j), area0(j,1), area0(j,2), area0(j,3)] = ...
            sailProfileArea(P(kk(j),:), ...
            xprof, ic0, level, mode, widthLimits);

    end

    originalOK = isfinite(w0);
    nOriginal = nnz(originalOK);

    assert(nOriginal >= 3, ...
        'Insufficient original-axis sections for R%d.', rid);

    % Same directional interpolant as A10
    F = griddedInterpolant({yy,xx}, Z, 'linear', 'none');

    selectedWidth = nan(numel(kk),1);
    selectedArea = nan(numel(kk),3);

    for j = find(originalOK(:))'

        ii = kk(j);

        % Twelve profiles passing through the same crest
        zz = F(cy(ii)+dy, cx(ii)+dx);

        wd = nan(1,numel(angles));
        ad = nan(numel(angles),3);

        for d = 1:numel(angles)

            [wd(d), ad(d,1), ad(d,2), ad(d,3)] = ...
                sailProfileArea(zz(d,:), ...
                q, ic, level, mode, widthLimits);

        end

        % A10 checks agreement with the original axis
        wa = wd(originalIndex);

        matching = isfinite(wa) && ...
            abs(wa-w0(j)) <= max(1.0, 0.15*w0(j));

        validDirections = find(isfinite(wd));

        if ~matching || numel(validDirections) < minDirections
            continue
        end

        % Select the same minimum-width direction as A10.
        % A10 also retains the original-axis width.
        [wDirectional, pos] = min(wd(validDirections));
        bestDirection = validDirections(pos);

        if w0(j) <= wDirectional

            selectedWidth(j) = w0(j);
            selectedArea(j,:) = area0(j,:);

        else

            selectedWidth(j) = wDirectional;
            selectedArea(j,:) = ad(bestDirection,:);

        end

    end

    good = isfinite(selectedWidth);
    nGood = nnz(good);

    assert(nGood >= 3 && ...
        nGood >= minSectionFraction*nOriginal, ...
        'A10 section QC not reproduced for R%d.', rid);

    % Verify that the selected sections are identical
    % to those retained by the original A10 calculation.
    assert(nOriginal == T.N_original_sections(i), ...
        'Original section-count mismatch for R%d.', rid);

    assert(nGood == T.N_QC_sections(i), ...
        'QC section-count mismatch for R%d.', rid);

    W = mean(selectedWidth(good));

    assert(abs(W-double(T.W_min_m(i))) < 1e-4, ...
        'A10 minimum-width mismatch for R%d.', rid);

    ridgeWidths(i) = W;
    ridgeAreas(i,:) = mean(selectedArea(good,:),1);
    sectionCounts(i) = nGood;

    fprintf('R%-5d  %5d       %6.2f m     %6.2f m       %6.2f m2\n', ...
        rid, nGood, T.W_min_m(i), W, ridgeAreas(i,2));

    clear F C Z S

end

% =========================================================
% GEOMETRIC RESULTS
% =========================================================

assert(all(isfinite(ridgeAreas(:))) && ...
       all(sectionCounts > 0), ...
    'Incomplete area calculation.');

meanArea = mean(ridgeAreas,1);

% Compare with the earlier straight-flank approximation
A_trapezoid = 0.5 .* double(T.W_min_m) .* ...
    (double(T.H_A35_m) + edgeOffset);

fprintf('\nOBSERVED INITIAL SAIL GEOMETRY\n');
fprintf('============================================\n');
fprintf('Ridges:                    %d\n', n);
fprintf('Total selected sections:   %d\n', sum(sectionCounts));
fprintf('Mean minimum sail width:   %.2f m\n', mean(ridgeWidths));
fprintf('Mean sail height:          %.2f m\n', ...
    mean(T.H_A35_m));

fprintf('\nMEAN CROSS-SECTIONAL AREA\n');
fprintf('============================================\n');
fprintf('Above sea level:           %.2f m2\n', meanArea(1));
fprintf('Above modal freeboard:     %.2f m2\n', meanArea(2));
fprintf('Above edge threshold:      %.2f m2\n', meanArea(3));
fprintf('Previous trapezoid:        %.2f m2\n', ...
    mean(A_trapezoid));
fprintf('Profile / trapezoid:       %.2f\n', ...
    meanArea(2)/mean(A_trapezoid));

% =========================================================
% POTENTIAL SNOW STORAGE OVER A 30 m WINDOW
% =========================================================

fprintf('\nPOTENTIAL SAIL-VOID SNOW STORAGE\n');
fprintf('============================================\n');
fprintf('Assumption: complete filling of available voids\n');

for p = porosity

    depth_cm = 100 .* p .* meanArea ./ windowWidth;

    fprintf('\nPorosity: %.0f%%\n', 100*p);

    fprintf('  Above-sea equivalent:    %.2f cm\n', depth_cm(1));
    fprintf('  Above-modal equivalent:  %.2f cm\n', depth_cm(2));
    fprintf('  Above-edge equivalent:   %.2f cm\n', depth_cm(3));

    fprintf('  Fraction of 19 cm (above modal): %.1f%%\n', ...
        100*depth_cm(2)/snowAccumulation);

end

fprintf('\nNo files saved or modified.\n');

% =========================================================
% LOCAL FUNCTION: A10 CREST-CONNECTED SAIL BOUNDARIES
% AND NUMERICAL INTEGRATION OF THE ACTUAL PROFILE
% =========================================================

function [w, Asea, Amode, Aedge] = ...
    sailProfileArea(z, q, ic, level, mode, limits)

    w = NaN;
    Asea = NaN;
    Amode = NaN;
    Aedge = NaN;

    z = double(z(:)');
    q = double(q(:)');

    if ~isfinite(z(ic)) || z(ic) <= level
        return
    end

    il = ic;

    while il > 1 && isfinite(z(il-1)) && z(il-1) > level
        il = il-1;
    end

    if il <= 1 || ~isfinite(z(il-1)) || z(il-1) > level
        return
    end

    ir = ic;

    while ir < numel(z) && ...
            isfinite(z(ir+1)) && z(ir+1) > level
        ir = ir+1;
    end

    if ir >= numel(z) || ...
            ~isfinite(z(ir+1)) || z(ir+1) > level
        return
    end

    dl = z(il)-z(il-1);
    dr = z(ir+1)-z(ir);

    if dl <= 0 || dr >= 0
        return
    end

    xl = q(il-1) + ...
        (level-z(il-1))*(q(il)-q(il-1))/dl;

    xr = q(ir) + ...
        (level-z(ir))*(q(ir+1)-q(ir))/dr;

    w = xr-xl;

    if ~isfinite(w) || w < limits(1) || w > limits(2)
        w = NaN;
        return
    end

    % Observed surface between the two threshold crossings
    x = [xl, q(il:ir), xr];
    h = [level, z(il:ir), level];

    % Integrated actual geometry (m2 per metre ridge length)
    Asea = trapz(x,h);
    Amode = trapz(x,h-mode);
    Aedge = trapz(x,h-level);

end
