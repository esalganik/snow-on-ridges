function d02_prepare_allies_magnaprobe()
% Reconstruct Allie's Ridge MP observations from raw CSV files.
% Fixed A1-A3 geometry, reference anchors, and rotations from diagnostic_03.
% The manually selected diagnostic_04 shifts MUST be supplied in
% inputs/allies_profile_offsets.csv; they are not estimated by this script.
% This makes reproduction non-interactive while preserving the original shifts.
% Source observations and the input offset table are never changed.

project_root = fileparts(fileparts(mfilename('fullpath')));
data_dir = fullfile(project_root,'data','Transect AR');
offset_file = fullfile(project_root,'inputs','allies_profile_offsets.csv');
out_dir = fullfile(project_root,'processed','allies_validation');
output_file = fullfile(out_dir,'allies_magnaprobe_prepared.mat');

if isfile(output_file)
    fprintf('Using existing Allie''s Ridge Magnaprobe data.\n');
    return;
end
assert(isfolder(data_dir),'Missing raw Magnaprobe folder: %s',data_dir);
assert(isfile(offset_file), ['Missing the reviewed alignment offsets: %s\n' ...
    'Do not substitute zero shifts: export allies_profile_offsets.csv from diagnostic_04.'],offset_file);
if ~isfolder(out_dir),mkdir(out_dir);end

reference_date = datetime(2020,2,28);
icecs_anchor_xy = [810 -240];
als_anchor_xy = [7 -15];
rotation_deg = -94;
ids = {'A1','A2','A3'};

% The exact source-file and timestamp matching from diagnostic_03.
files = dir(fullfile(data_dir,'**','magna+gem2-transect-*_ridgeA?.csv'));
assert(~isempty(files),'No raw Allie Ridge MP CSV files under %s',data_dir);
S = struct('date',{},'id',{},'time',{},'snow',{},'x_source',{}, ...
    'y_source',{},'x_fixed',{},'y_fixed',{},'x_als',{},'y_als',{});
for k=1:numel(files)
    fn=files(k).name;
    tok=regexp(fn,'ridge(A[123])\.csv$','tokens','once');
    date_tok=regexp(fn,'20\d{6}','match','once');
    if isempty(tok)||isempty(date_tok),continue;end
    snow_lines=readlines(fullfile(files(k).folder,fn));
    snow_lines=snow_lines(2:end);
    snow_lines=snow_lines(strlength(strtrim(snow_lines))>0);
    snow_cols=split(snow_lines,',');
    snow_time=strtrim(snow_cols(:,1));
    snow_depth=str2double(snow_cols(:,6));
    corrected_fn=regexprep(strrep(fn,'magna+gem2-transect-', ...
        'magnaprobe-transect-'),'\.csv$','-track-icecs-xy_corr.csv');
    corrected_file=fullfile(files(k).folder,corrected_fn);
    assert(isfile(corrected_file),'Missing corrected ICECS track: %s',corrected_file);
    track_lines=readlines(corrected_file);
    track_lines=track_lines(strlength(strtrim(track_lines))>0);
    track_cols=split(track_lines,',');
    track_time=strtrim(track_cols(:,1));
    track_x=str2double(track_cols(:,4));
    track_y=str2double(track_cols(:,5));
    [found,idx]=ismember(snow_time,track_time);
    assert(all(found),'Unmatched snow timestamps in %s',fn);
    good=isfinite(snow_depth)&isfinite(track_x(idx))&isfinite(track_y(idx));
    if ~any(good),continue;end
    S(end+1)=struct('date',datetime(date_tok,'InputFormat','yyyyMMdd'), ...
        'id',tok{1},'time',snow_time(good),'snow',snow_depth(good), ...
        'x_source',track_x(idx(good)),'y_source',track_y(idx(good)), ...
        'x_fixed',[],'y_fixed',[],'x_als',[],'y_als',[]); %#ok<AGROW>
end
assert(numel(S)==10,'Expected 10 MP transect visits, found %d',numel(S));

ref=struct('id',{},'x',{},'y',{});
for j=1:numel(ids)
    ii=find([S.date]==reference_date & strcmp({S.id},ids{j}));
    assert(numel(ii)==1,'Expected one February reference for %s',ids{j});
    x=S(ii).x_source(:);y=S(ii).y_source(:);
    [xu,~,ic]=unique(x);
    yu=accumarray(ic,y,[],@median);
    ref(j).id=ids{j};ref(j).x=xu;ref(j).y=yu;
end
R=[cosd(rotation_deg) -sind(rotation_deg); ...
   sind(rotation_deg)  cosd(rotation_deg)];
for k=1:numel(S)
    j=find(strcmp(ids,S(k).id),1);
    S(k).x_fixed=S(k).x_source;
    S(k).y_fixed=interp1(ref(j).x,ref(j).y,S(k).x_fixed,'linear','extrap');
    xy=R*([S(k).x_fixed(:)';S(k).y_fixed(:)']-icecs_anchor_xy(:));
    S(k).x_als=xy(1,:)'+als_anchor_xy(1);
    S(k).y_als=xy(2,:)'+als_anchor_xy(2);
end

% Reapply only the actual reviewed shifts (diagnostic_04 saveResult).
P=readtable(offset_file,'TextType','string');
required={'Transect','DateYYYYMMDD','Shift_m'};
assert(all(ismember(required,P.Properties.VariableNames)), ...
    'Offset CSV must contain Transect, DateYYYYMMDD, Shift_m');
shift_m=nan(numel(S),1);
for k=1:numel(S)
    date_number=year(S(k).date)*10000+month(S(k).date)*100+day(S(k).date);
    matched=string(P.Transect)==string(S(k).id) & ...
        double(P.DateYYYYMMDD)==date_number;
    assert(nnz(matched)==1,'Missing/duplicate reviewed offset for %s %s', ...
        S(k).id,datestr(S(k).date));
    shift_m(k)=double(P.Shift_m(matched));
    assert(isfinite(shift_m(k))&&abs(shift_m(k))<=100, ...
        'Invalid reviewed shift for %s %s',S(k).id,datestr(S(k).date));
end
S_adjusted=S;
for k=1:numel(S)
    j=find(strcmp({ref.id},S(k).id),1);
    x_new=S(k).x_fixed(:)+shift_m(k);
    y_new=interp1(ref(j).x(:),ref(j).y(:),x_new,'linear','extrap');
    xy=R*([x_new';y_new']-icecs_anchor_xy(:));
    S_adjusted(k).x_fixed=x_new;
    S_adjusted(k).y_fixed=y_new;
    S_adjusted(k).x_als=xy(1,:)'+als_anchor_xy(1);
    S_adjusted(k).y_als=xy(2,:)'+als_anchor_xy(2);
end
save(output_file, ...
    'S','S_adjusted','ref','icecs_anchor_xy','als_anchor_xy', ...
    'rotation_deg','shift_m');
fprintf('Prepared %d Allie Ridge visits from raw MP data.\n',numel(S));
end
