function [w,needFull]=regional_widths_from_profiles(z,q,ic,level,wlimits)
% Vectorized equivalent of width_from_crest for profiles in rows.
% The first non-finite or <=threshold value stops the connected interval.
% A non-finite boundary invalidates the width, exactly as in the scalar code.
q=q(:);
n=size(z,1); m=size(z,2);
assert(numel(q)==m && ic==round(ic) && ic>=1 && ic<=m);
w=nan(n,1); needFull=false(n,1);
if n==0, return; end
above=isfinite(z) & z>level;
center=above(:,ic);
if ic==1 || ic==m
    needFull=center; return
end
% MAX returns the first true index, hence the nearest stop on either side.
[hasL,dL]=max(~above(:,ic-1:-1:1),[],2);
[hasR,dR]=max(~above(:,ic+1:m),[],2);
needFull=center & (~hasL | ~hasR);
rows=find(center & hasL & hasR);
if isempty(rows),return;end
il=ic-dL(rows)+1; ir=ic+dR(rows)-1;
a=z(sub2ind([n m],rows,il-1));
b=z(sub2ind([n m],rows,il));
c=z(sub2ind([n m],rows,ir));
d=z(sub2ind([n m],rows,ir+1));
dl=b-a; dr=d-c;
valid=isfinite(a)&isfinite(b)&isfinite(c)&isfinite(d)& ...
    a<=level & d<=level & dl>0 & dr<0;
rows=rows(valid); il=il(valid); ir=ir(valid);
a=a(valid); c=c(valid); dl=dl(valid); dr=dr(valid);
% Preserve the original arithmetic ordering (multiply before division).
left=q(il-1)+(level-a).*(q(il)-q(il-1))./dl;
right=q(ir)+(level-c).*(q(ir+1)-q(ir))./dr;
ww=right-left;
valid=isfinite(ww)&ww>=wlimits(1)&ww<=wlimits(2);
w(rows(valid))=ww(valid);
end
