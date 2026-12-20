function B=pp_same_rank(A,T,m)
keys=@(X)X.record_id+"|"+X.model+"|"+X.method+"|"+X.summary+"|"+string(X.rank);
X=T(T.m==m,:);ka=keys(A);kx=keys(X);assert(numel(unique(kx))==height(X));
[ok,ix]=ismember(ka,kx);assert(all(ok));B=X(ix,:);assert(all(B.rank==A.rank));
end
