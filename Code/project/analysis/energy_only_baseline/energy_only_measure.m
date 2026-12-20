function [measured,packet]=energy_only_measure(q,B,k,envelope,path)
[N,d]=size(q);assert(k<d&&k>=1&&k==floor(k));
assert(isa(q,'double')&&isreal(q)&&all(isfinite(q),'all'));
assert(isequal(size(B),[d d])&&all(isfinite(B),'all'));
t=tic;rowScale=max(abs(B),[],2);assert(all(rowScale>0));
scaledB=B./rowScale;scaledRcond=rcond(scaledB);assert(scaledRcond>1e-14);
Y=(scaledB\(q'./rowScale))';assert(all(isfinite(Y),'all'));
if all(all(q==q(1,:))),Y=repmat(Y(1,:),N,1);end
y=Y(:,1:k);transformSeconds=toc(t);
packet=struct('version','retained_history','y',y,'rank',k,'dimension',d,'samples',N);
t=tic;save(path,'packet','envelope','-v6');writeSeconds=toc(t);
info=dir(path);t=tic;wire=load(path,'packet','envelope');readSeconds=toc(t);
assert(isequaln(wire.packet,packet)&&isequaln(wire.envelope,envelope),'Energy-only readback mismatch');
assert(isequal(sort(fieldnames(wire.packet)),sort({'version';'y';'rank';'dimension';'samples'})));
measured=struct('bytes',info.bytes,'transform_seconds',transformSeconds,'write_seconds',writeSeconds, ...
 'read_seconds',readSeconds,'readback_verified',true,'basis_rcond_row_scaled',scaledRcond);
delete(path);
end
