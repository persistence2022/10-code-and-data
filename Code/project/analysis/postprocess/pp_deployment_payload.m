function T=pp_deployment_payload(T,V)
assert(numel(unique(T.m))==1,'Call once per exponent and selection rule.');
required={'record_id','model','fold_id','method','summary','rank','dimension', ...
 'package_bytes','full_package_bytes','public_basis_bytes','public_basis_amortized_bytes','payload_ratio'};
assert(all(ismember(required,T.Properties.VariableNames))&&all(ismember(required,V.Properties.VariableNames)));
if ismember('payload_ratio_raw',T.Properties.VariableNames)
 error('Deployment correction expects original selected rows, not corrected input.');
end
T.payload_ratio_raw=T.payload_ratio;
T.public_basis_bytes_raw=T.public_basis_bytes;
T.public_basis_amortized_bytes_raw=T.public_basis_amortized_bytes;
T.deployment_shared_basis_bytes=zeros(height(T),1);
T.deployment_shared_basis_amortized_bytes=zeros(height(T),1);
T.deployment_cohort_records=zeros(height(T),1);
T.deployment_cohort_compressed_records=zeros(height(T),1);
key=@(x)x.model+"|"+x.fold_id+"|"+x.method+"|"+x.summary;
kt=key(T);kv=key(V);
for cohort=unique(kt)'
 selected=kt==cohort;reference=kv==cohort;
 N=sum(selected);ids=unique(V.record_id(reference));
 assert(N==numel(ids)&&numel(unique(T.record_id(selected)))==N&&all(ismember(T.record_id(selected),ids)), ...
  'Each selected cohort must include all and only its test records.');
 compressed=T.rank(selected)<T.dimension(selected);nCompressed=sum(compressed);
 bytes=unique(V.public_basis_bytes(reference&V.rank<V.dimension));
 assert(numel(bytes)==1&&isfinite(bytes)&&bytes>0,'Missing/ambiguous measured shared B file bytes.');
 allocation=0;if nCompressed>0,allocation=bytes;end
 T.deployment_shared_basis_bytes(selected)=allocation;
 T.deployment_shared_basis_amortized_bytes(selected)=allocation/N;
 T.deployment_cohort_records(selected)=N;
 T.deployment_cohort_compressed_records(selected)=nCompressed;
 assert(abs(sum(T.deployment_shared_basis_amortized_bytes(selected))-allocation)<=32*eps*max(allocation,1));
end
T.payload_ratio_deployment=(T.package_bytes+T.deployment_shared_basis_amortized_bytes)./T.full_package_bytes;
T.payload_ratio=T.payload_ratio_deployment;
assert(all(isfinite(T.payload_ratio))&&all(T.payload_ratio>=T.package_bytes./T.full_package_bytes));
end
