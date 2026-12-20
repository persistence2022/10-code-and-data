function bound=cert_linf_root_bound(delta,N,m)
delta=delta(:);m=m(:)';
bound=2*delta.*(max(N-1,0)/2).^(1./m);
end
