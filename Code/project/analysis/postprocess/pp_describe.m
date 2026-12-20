function [s,groups,w]=pp_describe(T,tol,certifying)
if nargin<3,certifying=true;end
[g,gn]=findgroups(T.group_id);G=numel(gn);ng=accumarray(g,1);w=1./ng(g)/G;
compressed=T.rank<T.dimension;cert=compressed&T.field_bound<=tol&T.control_bound<=tol;
actual=compressed&T.field_error<=tol&T.control_deficit<=tol;
groupCert=splitapply(@all,cert,g);groupActual=splitapply(@all,actual,g);groupComp=splitapply(@all,compressed,g);
block=splitapply(@(x)x(1),T.validation_block,g);family=splitapply(@(x)x(1),T.family,g);
for i=1:G,assert(numel(unique(T.validation_block(g==i)))==1&&numel(unique(T.family(g==i)))==1);end
groups=table(gn,block,family,ng,groupCert,groupActual,groupComp, ...
 'VariableNames',{'group_id','validation_block','family','records','certified_compression','actual_pass_compression','compressed'});
s=struct('records',height(T),'groups',G,'blocks',numel(unique(T.validation_block)), ...
 'raw_record_certified_compression_rate',mean(cert),'weighted_record_certified_compression_rate',sum(w.*cert), ...
 'group_certified_compression_rate',mean(groupCert),'weighted_record_actual_pass_compression_rate',sum(w.*actual), ...
 'group_actual_pass_compression_rate',mean(groupActual),'weighted_record_compression_rate',sum(w.*compressed), ...
 'group_compression_rate',mean(groupComp),'weighted_median_payload',pp_weighted_quantile(T.payload_ratio,w,.5), ...
 'certifying_interface',logical(certifying));
if ~certifying
 s.raw_record_certified_compression_rate=nan;s.weighted_record_certified_compression_rate=nan;s.group_certified_compression_rate=nan;
end
names={'payload_ratio','rank','field_error','control_deficit','field_bound','control_bound', ...
 'encoder_seconds','receiver_seconds','serialization_seconds','sequential_encoder_seconds','sequential_receiver_seconds', ...
 'numeric_root_budget_relative_peak','payload_ratio_raw','payload_ratio_deployment'};
for j=1:numel(names)
 name=names{j};if ~ismember(name,T.Properties.VariableNames),continue;end
 v=T.(name);assert(all(~isnan(v)));qq=pp_weighted_quantile(v,w,[.5 .95]);
 s.([name '_weighted_mean'])=sum(w.*v);s.([name '_weighted_median'])=qq(1);s.([name '_weighted_p95'])=qq(2);s.([name '_max'])=max(v);
end
s.utility_group_gate=certifying&&s.group_certified_compression_rate>=.5;
s.utility_payload_gate=s.weighted_median_payload<=.75;
s.utility_both=s.utility_group_gate&&s.utility_payload_gate;
s.observed_energy_utility=~certifying&&s.group_actual_pass_compression_rate>=.5&&s.utility_payload_gate;
end
