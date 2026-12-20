function A=pp_energy_rank(T,E,method,m)
e=E(E.method==method&logical(E.selected),:);assert(height(e)==1);
A=T(T.method==method&T.summary=="axis"&T.rank==e.rank&T.m==m,:);
assert(height(A)==numel(unique(T.record_id))&&numel(unique(A.record_id))==height(A));
A.energy_threshold=repmat(e.energy_threshold,height(A),1);
end
