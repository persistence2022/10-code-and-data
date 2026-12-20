function b=cert_box_decisions_exact(pred,lo,hi,opts)
if nargin<4,opts=struct;end
if ~isfield(opts,'tau'),opts.tau=.05;end
b=cert_box_decisions_general(pred,lo,hi,opts);
[inner,outer]=exact_exact_nearcritical_sets(lo,hi,opts.tau);
assert(all(~b.inner|inner,'all')&&isequal(b.outer,outer));
b.inner=inner;
end
