function [Lf,Ls] = partition_cached_segments(segments,angles,original_m,px,py,minSegment,tolerance)
% Split exact valid A1 sampled intervals using the original half-open
% polygon-edge rule and original sequential accumulation. Rows are
% [v,uStart,uEnd] in scan-angle coordinates and original transect order.
% No interpolation, resampling, ridge detection or approximations here.
assert(numel(segments)==numel(angles) && numel(angles)==numel(original_m), ...
    'Segment cache does not match directional metadata.');
px=px(:); py=py(:);
assert(numel(px)==numel(py) && numel(px)>=4 && ...
    px(1)==px(end) && py(1)==py(end),'Expected a closed SYI polygon.');
n=numel(angles); Lf=zeros(n,1); Ls=zeros(n,1);
for aa=1:n
    rows=segments{aa};
    assert(isnumeric(rows) && size(rows,2)==3 && all(isfinite(rows(:))), ...
        'Invalid A1 segment cache at angle %.0f.',angles(aa));
    assert(all(diff(rows(:,1))>=0) && all(rows(:,3)-rows(:,2)>=minSegment), ...
        'Invalid segment order or length at angle %.0f.',angles(aa));
    rawLength=sum(rows(:,3)-rows(:,2));
    assert(abs(rawLength-original_m(aa))<=1e-10*max(original_m(aa),1), ...
        'Cached intervals do not reproduce A1 length at angle %.0f. Rebuild A14.',angles(aa));
    th=deg2rad(angles(aa)); ct=cos(th); st=sin(th);
    pu=ct*px+st*py; pv=-st*px+ct*py;
    edge_u0=pu(1:end-1); edge_u1=pu(2:end);
    edge_v0=pv(1:end-1); edge_v1=pv(2:end);
    edge_vmin=min(edge_v0,edge_v1); edge_vmax=max(edge_v0,edge_v1);
    edge_dv=edge_v1-edge_v0; vLow=min(pv); vHigh=max(pv);
    lf=0; ls=0; lastV=NaN;
    for k=1:size(rows,1)
        v0=rows(k,1);
        if v0~=lastV
            if v0>=vLow && v0<=vHigh
                hit=(v0>=edge_vmin) & (v0<edge_vmax) & (edge_dv~=0);
                uHits=edge_u0(hit)+(v0-edge_v0(hit)).* ...
                    (edge_u1(hit)-edge_u0(hit))./edge_dv(hit);
                uHits=sort(uHits(:));
                assert(mod(numel(uHits),2)==0, ...
                    'Odd number of SYI polygon intersections at angle %.0f, v=%.3f.',angles(aa),v0);
                low=uHits(1:2:end); high=uHits(2:2:end);
            else
                low=zeros(0,1); high=zeros(0,1);
            end
            lastV=v0;
        end
        u0=rows(k,2); u1=rows(k,3); seg=u1-u0;
        syiLen=sum(max(0,min(u1,high)-max(u0,low)));
        syiLen=min(seg,max(0,syiLen));
        ls=ls+syiLen; lf=lf+(seg-syiLen);
    end
    Lf(aa)=lf; Ls(aa)=ls;
    err=abs(lf+ls-original_m(aa))/max(original_m(aa),1);
    assert(isfinite(err)&&err<=tolerance, ...
        'Cached polygon partition differs from A1 at angle %.0f (%.3f%%).',angles(aa),100*err);
end
end
