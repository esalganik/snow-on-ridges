function [widths,nExtended]=regional_batch_widths(F,x,y,dx,dy,q,ic,level,wlimits)
% Same original 12 directional grids, but batch queries and only extend
% profiles whose crest-connected run has not yet reached both boundaries.
% No interpolation extrapolation, resolution, thresholds or QC are changed.
x=x(:); y=y(:);
nA=size(dx,1); n=numel(x);
assert(numel(y)==n && isequal(size(dx),size(dy)) && size(dx,2)==numel(q));
nExtended=0;
if n==0, widths=nan(0,nA); return; end
% Rows are direction-fastest, crossing-slowest, matching original loops.
xx=reshape(repelem(x,nA),[],1);
yy=reshape(repelem(y,nA),[],1);
aa=repmat((1:nA)',n,1);
% Use exactly the stored full-grid offsets for both passes.
short=find(abs(q)<=12);
if isempty(short) || ~ismember(ic,short), short=1:numel(q); end
icShort=find(short==ic,1);
z=query_profiles(F,yy,xx,dy(aa,short),dx(aa,short));
[w,needFull]=regional_widths_from_profiles(z,q(short),icShort,level,wlimits);
if any(needFull) && numel(short)<numel(q)
    jj=find(needFull);
    nExtended=numel(jj);
    outer=setdiff(1:numel(q),short,'stable');
    zFull=nan(numel(jj),numel(q),'like',z);
    zFull(:,short)=z(jj,:);
    zFull(:,outer)=query_profiles(F,yy(jj),xx(jj), ...
        dy(aa(jj),outer),dx(aa(jj),outer));
    w(jj)=regional_widths_from_profiles(zFull,q,ic,level,wlimits);
end
widths=reshape(w,nA,n).';
end

function z=query_profiles(F,y,x,dy,dx)
% Paired coordinate vectors, not meshgrid/ndgrid arrays. Reshape preserves
% the original direction/profile indexing and arithmetic.
Yq=y+dy;
Xq=x+dx;
z=reshape(F(Yq(:),Xq(:)),size(Yq));
end
