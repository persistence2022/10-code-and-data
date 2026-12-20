function w=ff_weights(T)
[g,~]=findgroups(T.group_id);n=accumarray(g,1);w=1./(numel(n)*n(g));
assert(abs(sum(w)-1)<1e-12);
end
