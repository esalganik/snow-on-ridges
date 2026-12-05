function c02_align_als()
% Re-run original fr_sail_rerun.m alignment (no charts/no pauses).
root=fileparts(fileparts(mfilename('fullpath')));
inFile=fullfile(root,'processed','r1_als_rebuilt.mat');
if ~isfile(inFile), error('Run c01_import_als first.'); end
D=load(inFile); R=D.rebuilt;
keys={'fb_11_12','fb_11_19','fb_11_30','fb_12_24','fb_12_25','fb_01_16','fb_01_21','fb_01_28','fb_02_04','fb_02_12','fb_02_17','fb_02_27'};
fb_fr=cat(3,R.(keys{1}),R.(keys{2}),R.(keys{3}),R.(keys{4}), ...
 R.(keys{5}),R.(keys{6}),R.(keys{7}),R.(keys{8}),R.(keys{9}),R.(keys{10}),R.(keys{11}),R.(keys{12}));
t=datetime({'12-Nov-2019','19-Nov-2019','30-Nov-2019','24-Dec-2019', ...
 '25-Dec-2019','16-Jan-2020','21-Jan-2020','28-Jan-2020', ...
 '04-Feb-2020','12-Feb-2020','17-Feb-2020','27-Feb-2020'});
h_mod=[.223 .230 .220 .190 .150 .172 .160 .160 .203 .231 .229 .212];
[ny,nx,n_scan]=size(fb_fr);
fb_fr_interp=fb_fr;
[X_grid,Y_grid]=meshgrid(1:nx,1:ny);
for k=1:n_scan
 slice=fb_fr(:,:,k);
 valid_mask=~isnan(slice);
 if any(~valid_mask(:)) && nnz(valid_mask)>3
  F=scatteredInterpolant(X_grid(valid_mask),Y_grid(valid_mask),slice(valid_mask),'linear','nearest');
  fb_fr_interp(:,:,k)=F(X_grid,Y_grid);
 end
end
min_peak_distance=5; num_peaks_to_use=20;
peak_prominence_percentile=50; max_shift_x=20; max_shift_y=20; alpha=0.8;
ref_idx=1; reference_scan=fb_fr_interp(:,:,ref_idx);
peak_prominence=prctile(fb_fr_interp(:),peak_prominence_percentile);
ref_peaks=detect_2d_peaks(reference_scan,min_peak_distance,peak_prominence);
[~,idx]=sort(ref_peaks.intensity,'descend'); idx=idx(1:min(num_peaks_to_use,numel(idx)));
ref_peaks.x=ref_peaks.x(idx); ref_peaks.y=ref_peaks.y(idx);
fb_fr_aligned=zeros(size(fb_fr_interp)); fb_fr_aligned(:,:,1)=reference_scan;
shifts=zeros(n_scan,2);
for k=2:n_scan
 current_scan=fb_fr_interp(:,:,k);
 curr_peaks=detect_2d_peaks(current_scan,min_peak_distance,peak_prominence);
 [~,idx]=sort(curr_peaks.intensity,'descend'); idx=idx(1:min(num_peaks_to_use,numel(idx)));
 curr_peaks.x=curr_peaks.x(idx); curr_peaks.y=curr_peaks.y(idx);
 best_cost=inf; best_shift=[0 0];
 for dx=-max_shift_x:max_shift_x
  for dy=-max_shift_y:max_shift_y
   shifted_scan=circshift(current_scan,[round(dy),round(dx)]);
   peak_cost=compute_peak_distance(ref_peaks.x,ref_peaks.y,curr_peaks.x+dx,curr_peaks.y+dy);
   correlation_cost=-compute_normalized_correlation(reference_scan,shifted_scan);
   total_cost=alpha*peak_cost+(1-alpha)*correlation_cost;
   if total_cost<best_cost, best_cost=total_cost; best_shift=[dx dy]; end
  end
 end
 fb_fr_aligned(:,:,k)=circshift(current_scan,[round(best_shift(2)),round(best_shift(1))]);
 shifts(k,:)=best_shift;
 fprintf('%2d  %s  xshift=%+d  yshift=%+d\n',k,datestr(t(k)),best_shift(1),best_shift(2));
end
x_reg=D.x_reg; y_reg=D.y_reg;
output=fullfile(root,'processed','r1_als_aligned_rebuilt.mat');
save(output,'fb_fr','fb_fr_aligned','t','h_mod','x_reg','y_reg','shifts','-v7.3');
fprintf('Saved: %s\n',output);
end

function peaks = detect_2d_peaks(data, min_distance, prominence)
    [ny, nx] = size(data);
    px = [];
    py = [];
    intensities = [];
    
    for i = 2:ny-1
        for j = 2:nx-1
            val = data(i,j);
            if val <= prominence
                continue;
            end
            neighbors = [data(i-1,j), data(i+1,j), data(i,j-1), data(i,j+1), ...
                        data(i-1,j-1), data(i+1,j+1), data(i-1,j+1), data(i+1,j-1)];
            if all(val >= neighbors)
                px = [px; j];
                py = [py; i];
                intensities = [intensities; val];
            end
        end
    end
    
    if min_distance > 1 && ~isempty(px)
        [intensities, sort_idx] = sort(intensities, 'descend');
        px = px(sort_idx);
        py = py(sort_idx);
        keep = true(length(px), 1);
        for i = 1:length(px)
            if ~keep(i), continue; end
            dist = sqrt((px - px(i)).^2 + (py - py(i)).^2);
            keep(dist < min_distance & dist > 0) = false;
        end
        px = px(keep);
        py = py(keep);
        intensities = intensities(keep);
    end
    
    peaks.x = px;
    peaks.y = py;
    peaks.intensity = intensities;
end

function cost = compute_peak_distance(ref_x, ref_y, curr_x, curr_y)
    if isempty(ref_x) || isempty(curr_x)
        cost = 1e10;
        return;
    end
    total_dist = 0;
    n_matched = 0;
    for i = 1:length(ref_x)
        dist = sqrt((curr_x - ref_x(i)).^2 + (curr_y - ref_y(i)).^2);
        min_dist = min(dist);
        if min_dist < 50
            total_dist = total_dist + min_dist;
            n_matched = n_matched + 1;
        end
    end
    if n_matched == 0
        cost = 1e10;
    else
        cost = total_dist / n_matched;
    end
end

function corr = compute_normalized_correlation(ref, curr)
    ref_mean = mean(ref(:));
    ref_std = std(ref(:));
    curr_mean = mean(curr(:));
    curr_std = std(curr(:));
    if ref_std == 0 || curr_std == 0
        corr = 0;
        return;
    end
    ref_norm = (ref - ref_mean) / ref_std;
    curr_norm = (curr - curr_mean) / curr_std;
    corr = sum(ref_norm(:) .* curr_norm(:)) / numel(ref);
end

