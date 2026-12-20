function q=pp_weighted_quantile(x,w,p)
x=x(:);w=w(:);assert(numel(x)==numel(w)&&all(w>=0)&&sum(w)>0&&all(~isnan(x)));
[x,ix]=sort(x);w=w(ix);keep=w>0;x=x(keep);w=w(keep);c=cumsum(w)/sum(w);
q=zeros(size(p));for j=1:numel(p),i=find(c>=p(j)-8*eps,1);if isempty(i),i=numel(x);end;q(j)=x(i);end
end
