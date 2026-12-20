function S=pp_select_rank(T,tol)
ids=unique(T.record_id,'stable');rows=zeros(numel(ids),1);
for i=1:numel(ids)
 ix=find(T.record_id==ids(i));[~,o]=sort(T.rank(ix));ix=ix(o);
 pass=T.field_bound(ix)<=tol&T.control_bound(ix)<=tol&T.rank(ix)<T.dimension(ix);
 j=find(pass,1);if isempty(j),j=find(T.rank(ix)==T.dimension(ix),1);end
 assert(~isempty(j),'Missing identity fallback');rows(i)=ix(j);
end
S=T(rows,:);
end
