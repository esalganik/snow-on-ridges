function c04_keel_metrics()
% Reproduce R1 keel geometry from reconstructed raw ROV survey grids.
% Preserve the exact edge-definition semantics used by Fig2_R1.m.
% In MATLAB, [edges(ix) -0.5] is a two-element concatenation;
% the legacy expression min([edges(ix) -0.5]) therefore imposes
% a -0.5-m upper bound, it does NOT subtract 0.5 m.
% This distinction changes the detected keel widths substantially.
root=fileparts(fileparts(mfilename('fullpath')));
A=load(fullfile(root,'processed','r1_rov_registered_rebuilt.mat'));
x=A.x_rov_reg; y=A.y_rov_reg; D=A.d_fr_reg;
[ny,nx,ns]=size(D);
cor=[0 .03 .375 -.1075 .4 .0375 -.04 -.1575 .10];
assert(numel(cor)==ns,'ROV correction count does not match survey count.');
B=ones(6)/36;
d_fr_sm=nan(size(D));
for k=1:ns, d_fr_sm(:,:,k)=conv2(D(:,:,k)+cor(k),B,'same'); end
min_left_idx=nan(ny,ns); min_right_idx=nan(ny,ns);
keel_width=nan(ny,ns); d_avg=nan(ny,ns); d_max=nan(ny,ns);
keel_area=nan(ny,ns); h_li_left=nan(ny,ns); h_li_right=nan(ny,ns);
for k=1:ns
 for j=1:ny
  z=-d_fr_sm(j,:,k); z_clean=z; z_clean(x < -25 | x > 15)=NaN;
  [zmin,idx]=min(z_clean,[],'omitnan');
  % Need 150 grid samples on both sides for the historical flank tests.
  % Previous condition idx<=241 rejected every valid crest on the 401-column grid.
  if ~isfinite(zmin) || idx<=150 || idx+150>nx, continue; end
  % Legacy 0.2-m histogram modes; level reference limited to [-3,-0.5] m.
  [N,edges]=histcounts(z(idx-150:idx-30),'BinWidth',.2);
  if isempty(N) || ~any(N), continue; end
  [~,ix]=max(N); hl=max(min(edges(ix),-0.5),-3.0);
  [N,edges]=histcounts(z(idx+30:idx+150),'BinWidth',.2);
  if isempty(N) || ~any(N), continue; end
  [~,ix]=max(N); hr=max(min(edges(ix),-0.5),-3.0);
  leftFirst=find(fliplr(z(idx-150:idx))>hl-.5,1,'first');
  rightFirst=find(z(idx:idx+150)>hr-.5,1,'first');
  if isempty(leftFirst) || isempty(rightFirst), continue; end
  fl=idx-leftFirst; fr=idx+rightFirst;
  if fl<=90 || fr+100>nx, continue; end
  wl=fliplr(z(fl-90:fl)); wr=z(fr:fr+100);
  il1=find(diff(wl)<0,1,'first'); il3=find(wl>hl,1,'first');
  ir1=find(diff(wr)<0,1,'first'); ir3=find(wr>hr,1,'first');
  % Match MATLAB's legacy min([candidate1 candidate2]) behavior:
  % one candidate is sufficient; an empty candidate is omitted.
  leftCandidates=[il1 il3];
  rightCandidates=[ir1 ir3];
  if isempty(leftCandidates) || isempty(rightCandidates), continue; end
  il=fl-min(leftCandidates); ir=fr+min(rightCandidates);
  if ir<=il, continue; end
  min_left_idx(j,k)=il; min_right_idx(j,k)=ir;
  h_li_left(j,k)=hl; h_li_right(j,k)=hr;
  d_max(j,k)=zmin;
  d_avg(j,k)=mean(z(il:ir));
  keel_width(j,k)=x(ir)-x(il);
  excessDraft=max(d_fr_sm(j,il:ir,k)-mean([-hl,-hr]),0);
  keel_area(j,k)=trapz(x(il:ir),excessDraft);
 end
 fprintf('ROV keel metrics %d/%d, valid sections=%d\n',k,ns,nnz(isfinite(keel_width(:,k))));
end
if ~any(isfinite(keel_width(:)))
 error(['No valid keel sections were calculated. Check the bounds/thresholds ', ...
        'and compare registered ROV profiles before proceeding.']);
end
keel_width_mean=mean(keel_width,1,'omitnan');
keel_draft_mean=mean(d_avg,1,'omitnan');
keel_max_draft_mean=mean(d_max,1,'omitnan');
keel_area_mean=mean(keel_area,1,'omitnan');
fprintf('Keel mean width across scans: %.3f m; survey SD: %.3f m\n', ...
 mean(keel_width_mean,'omitnan'),std(keel_width_mean,0,'omitnan'));
out=fullfile(root,'processed','r1_keel_metrics.mat');
save(out,'keel_width','keel_width_mean','keel_draft_mean', ...
 'keel_max_draft_mean','keel_area','keel_area_mean','min_left_idx', ...
 'min_right_idx','h_li_left','h_li_right','d_fr_sm','-v7.3');
end
