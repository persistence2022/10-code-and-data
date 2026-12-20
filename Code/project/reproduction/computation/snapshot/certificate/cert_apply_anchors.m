function enhanced=cert_apply_anchors(packet,public,out,anchorPacket,opts)
if nargin<5,opts=struct;end
if ~isfield(opts,'numerical_budget'),opts.numerical_budget=true;end
t0=tic;m=packet.m;ix=double(anchorPacket.indices(:));nm=numel(m);
assert(isequal(anchorPacket.m,m)&&anchorPacket.T==packet.T&&anchorPacket.samples==packet.samples);
assert(all(ix>=1&ix<=size(public.H,1))&&numel(unique(ix))==numel(ix));
allowed={'version','indices','roots','budget','T','m','samples','selection_algorithm','formal_directed_rounding_certificate'};
assert(all(ismember(fieldnames(anchorPacket),allowed)),'Unexpected anchor packet field.');
assert(isequal(size(anchorPacket.roots),[numel(ix) nm]));
assert(all(isfinite([anchorPacket.roots(:);anchorPacket.budget(:)]))&&all(anchorPacket.roots(:)>=0&anchorPacket.budget(:)>=0));
if packet.identity_fallback,G=public.H;elseif isfield(public,'G'),G=public.G;else,G=public.H*public.B;end
[retained,budget]=cert_rf_root(packet.y,m);allR=[retained;packet.rho];
anchorBudget=zeros(size(anchorPacket.budget));modelBudget=zeros(size(out.numerical_root_budget));
if opts.numerical_budget
 allR=allR+[budget;packet.numeric.rho_budget];anchorBudget=anchorPacket.budget;
 modelBudget=out.numerical_root_budget;
end
al=max(0,anchorPacket.roots-anchorBudget);au=anchorPacket.roots+anchorBudget;
P=size(G,1);lowerRoot=zeros(P,nm);upperRoot=inf(P,nm);
for a=1:numel(ix)
 ga=G(ix(a),:);
 delta=min(abs(G-ga)*allR,abs(G+ga)*allR);
 if opts.numerical_budget
  arithmetic=cert_gamma(size(G,2)+3)*((abs(G)+abs(ga))*allR);
  delta=delta+arithmetic+modelBudget+modelBudget(ix(a),:);
 end
 lowerRoot=max(lowerRoot,al(a,:)-delta);upperRoot=min(upperRoot,au(a,:)+delta);
end
anchorLo=max(0,lowerRoot).^m/packet.T;anchorHi=upperRoot.^m/packet.T;
if opts.numerical_budget,anchorLo=anchorLo*(1-32*eps);anchorHi=anchorHi*(1+32*eps);end
enhanced=struct('version','anchor_information    ','indices',ix, ...
 'anchor_only_lower',anchorLo,'anchor_only_upper',anchorHi, ...
 'axis',intersect(out.axis,out.predJ,anchorLo,anchorHi,opts), ...
 'joint',intersect(out.joint,out.predJ,anchorLo,anchorHi,opts), ...
 'decode_seconds',toc(t0),'new_predicted_rainflow_channels',size(packet.y,2), ...
 'formal_directed_rounding_certificate',false);
end
function b=intersect(base,pred,anchorLo,anchorHi,opts)
lo=max(base.lower,anchorLo);hi=min(base.upper,anchorHi);
assert(all(lo<=hi,'all'),'Inconsistent anchor and compression intervals; do not clamp.');
b=cert_box_decisions_general(pred,lo,hi,opts);
end
