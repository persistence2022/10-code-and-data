function q=ff_quantile(x,w,p)
assert(numel(x)==numel(w)&&~any(isnan(x))&&all(w>=0));
[x,ix]=sort(x(:));w=w(ix);keep=w>0;x=x(keep);w=w(keep);cs=cumsum(w)/sum(w);q=zeros(size(p));
for j=1:numel(p),k=find(cs>=p(j)-8*eps,1);if isempty(k),k=numel(x);end;q(j)=x(k);end
end
