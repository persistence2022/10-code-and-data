function [records,summary]=ff_source_costs(selected)
keys={'model','method','summary'};
keep=[keys,{'record_id','group_id','validation_block','encoder_seconds','receiver_seconds', ...
 'sequential_encoder_seconds','sequential_receiver_seconds'}];
records=selected(selected.analysis=="m3_primary",keep);
records.source_rank_search_kernels_seconds=records.sequential_encoder_seconds+records.sequential_receiver_seconds;
assert(all(isfinite(records.source_rank_search_kernels_seconds)&records.source_rank_search_kernels_seconds>=0));
combinations=unique(records(:,keys),'rows');rows={};
costs={'encoder_seconds','receiver_seconds','sequential_encoder_seconds','sequential_receiver_seconds','source_rank_search_kernels_seconds'};
for j=1:height(combinations)
 ix=records.model==combinations.model(j)&records.method==combinations.method(j)&records.summary==combinations.summary(j);
 T=records(ix,:);w=ff_weights(T);s=table2struct(combinations(j,:));s.records=height(T);
 for k=1:numel(costs)
  name=costs{k};v=T.(name);q=ff_quantile(v,w,[.5 .95]);
  s.([name '_weighted_median'])=q(1);s.([name '_weighted_p95'])=q(2);s.([name '_weighted_mean'])=sum(v.*w);
 end
 rows{end+1}=s;
end
summary=struct2table([rows{:}]);
end
