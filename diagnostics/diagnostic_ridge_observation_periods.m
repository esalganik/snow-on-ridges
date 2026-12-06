% =========================================================
% DIAGNOSTIC - TRACKED RIDGE OBSERVATION PERIODS
%
% Reports first and last valid observation dates,
% observation duration and sail widening by ice type.
%
% Read-only. No reprocessing or figures.
% =========================================================

clear; clc;

projectDir = fileparts(fileparts(mfilename('fullpath')));

S = load(fullfile(projectDir,'processed', ...
    'ridge_width_corrected.mat'),'CorrectedObservations');

T = S.CorrectedObservations;

% Apply observation QC
valid = logical(T.QCpass) & ...
    isfinite(T.W_min_m) & T.W_min_m>0 & ...
    isfinite(T.H_A35_m) & T.H_A35_m>0 & ...
    isfinite(T.WH_min) & T.WH_min>0 & ...
    isfinite(T.Snow30_cm) & ...
    isfinite(T.SeasonDay);

T = T(valid,:);

% Convert observation dates to numeric MATLAB dates
if isdatetime(T.DateNum)
    dn = datenum(T.DateNum);
else
    dn = double(T.DateNum);
end

% Ridge-specific statistics
ids = unique(T.RidgeID);
N = numel(ids);

firstDate = nan(N,1);
lastDate  = nan(N,1);
duration  = nan(N,1);
widening  = nan(N,1);
nObs      = zeros(N,1);
iceType   = strings(N,1);

for k = 1:N

    ix = find(T.RidgeID == ids(k));

    if numel(ix)<2
        continue
    end

    [~,order] = sort(dn(ix));
    ix = ix(order);

    i1 = ix(1);
    i2 = ix(end);

    firstDate(k) = dn(i1);
    lastDate(k)  = dn(i2);
    duration(k)  = dn(i2)-dn(i1);

    widening(k) = T.W_min_m(i2)-T.W_min_m(i1);

    iceType(k) = string(T.IceType(i1));
    nObs(k) = numel(ix);

end

% Retain ridges with at least two valid observations
keep = nObs>=2;

R = table(ids(keep),iceType(keep), ...
    datetime(firstDate(keep),'ConvertFrom','datenum'), ...
    datetime(lastDate(keep),'ConvertFrom','datenum'), ...
    duration(keep),widening(keep),nObs(keep), ...
    'VariableNames',{'RidgeID','IceType', ...
    'FirstDate','LastDate','Duration_days', ...
    'Widening_m','Nobservations'});

R.FirstDate.Format = 'dd-MMM-yyyy';
R.LastDate.Format  = 'dd-MMM-yyyy';

disp(R)

fprintf('\nTotal ridges: %d\n',height(R));
fprintf('Total observations: %d\n',sum(R.Nobservations));

% =========================================================
% SUMMARY BY ICE TYPE
% =========================================================

for typ = ["FYI","SYI"]

    q = keep & iceType==typ;

    fprintf('\n========================================\n');
    fprintf('%s RIDGES (N = %d)\n',char(typ),nnz(q));
    fprintf('========================================\n');

    fprintf('Mean widening: %.2f m\n',mean(widening(q)));

    fprintf('\nFirst observation dates:\n');
    fprintf('  Earliest: %s\n',datestr(min(firstDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Latest:   %s\n',datestr(max(firstDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Mean:     %s\n',datestr(mean(firstDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Median:   %s\n',datestr(median(firstDate(q)), ...
        'dd-mmm-yyyy'));

    fprintf('\nLast observation dates:\n');
    fprintf('  Earliest: %s\n',datestr(min(lastDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Latest:   %s\n',datestr(max(lastDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Mean:     %s\n',datestr(mean(lastDate(q)), ...
        'dd-mmm-yyyy'));
    fprintf('  Median:   %s\n',datestr(median(lastDate(q)), ...
        'dd-mmm-yyyy'));

    fprintf('\nObservation duration:\n');
    fprintf('  Mean:   %.1f days\n',mean(duration(q)));
    fprintf('  Median: %.1f days\n',median(duration(q)));
    fprintf('  Range:  %.1f to %.1f days\n', ...
        min(duration(q)),max(duration(q)));

end