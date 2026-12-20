function [boot,point]=pp_bootstrap(T,blocks,counts,tol)
[~,groups,w]=pp_describe(T,tol,true);[ok,gb]=ismember(groups.validation_block,blocks);assert(all(ok));
blockG=accumarray(gb,1,[numel(blocks) 1]);blockPass=accumarray(gb,double(groups.certified_compression),[numel(blocks) 1]);
bootGroup=(counts*blockPass)./(counts*blockG);
[g,~]=findgroups(T.group_id);ng=accumarray(g,1);[x,order]=sort(T.payload_ratio);
[ok,rb]=ismember(T.validation_block(order),blocks);assert(all(ok));
W=counts(:,rb)./ng(g(order))';mass=sum(W,2);cum=cumsum(W,2);
idx=sum(cum<.5*mass-8*eps*mass,2)+1;idx=min(idx,numel(x));bootMedian=x(idx);
boot=[bootGroup bootMedian];point=[mean(groups.certified_compression),pp_weighted_quantile(T.payload_ratio,w,.5)];
end
