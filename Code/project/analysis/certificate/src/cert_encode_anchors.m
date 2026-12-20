function [packet,timing]=cert_encode_anchors(q,H,anchors,T,m)
if nargin<5,m=[3 5];end
t0=tic;ix=anchors.indices(:);[N,d]=size(q);
assert(size(H,2)==d&&all(ix>=1&ix<=size(H,1))&&numel(unique(ix))==numel(ix));
validateattributes(T,{'double'},{'scalar','real','finite','positive'});
if all(q==q(1,:),'all')
    R=zeros(numel(ix),numel(m));budget=R;
else
    stress=q*H(ix,:)';[R,budget]=cert_rf_root(stress,m);
    linf=cert_gamma(d)*(abs(H(ix,:))*max(abs(q),[],1)');
    budget=budget+cert_linf_root_bound(linf,N,m);
end
packet=struct('version','anchor_information    ','indices',uint32(ix), ...
    'roots',R,'budget',budget,'T',T,'m',m,'samples',N, ...
    'selection_algorithm',anchors.algorithm, ...
    'formal_directed_rounding_certificate',false);
timing=struct('encode_seconds',toc(t0),'source_rainflow_channels',numel(ix), ...
    'numeric_payload_bytes',4*numel(ix)+8*(numel(R)+numel(budget)), ...
    'scope','actual numeric arrays only; fixed metadata and MAT container separate');
end
