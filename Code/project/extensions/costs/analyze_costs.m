function execution=analyze_costs
here=fileparts(mfilename('fullpath'));stage=fileparts(here);
base=fullfile(fileparts(stage),'analysis');
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
started=datetime('now','TimeZone','UTC');timer=tic;
source=fullfile(base,'postprocess','results','evaluation','selected_records_primary_sensitivity.csv');
energy=fullfile(base,'energy_only_baseline','results','evaluation','energy_only_records.csv');
P=readtable(source,'Delimiter',',','VariableNamingRule','preserve','TextType','string');
P=P(P.analysis=="m3_primary"&P.m==3&abs(P.tolerance-.05)<eps,:);
assert(height(P)==5376&&numel(unique(P.record_id))==336);
E=readtable(energy,'Delimiter',',','VariableNamingRule','preserve','TextType','string');
assert(height(E)==1344);
parts={};
for mo=["single6","multilevel54"]
 for method=["PCA","response_POD"]
  for kind=["axis","joint8","axis_anchor16","joint8_anchor16","energy_only"]
   if kind=="energy_only"
    e=E(E.model==mo&E.method==method,:);assert(height(e)==336,'Missing exact method label in energy data.');
    reference=P(P.model==mo&P.method==method&P.summary=="axis",:);
    [found,ix]=ismember(e.record_id,reference.record_id);assert(all(found));v=reference(ix,:);
    assert(all(e.fold_id==v.fold_id)&all(e.group_id==v.group_id));
    measured=e.energy_only_package_bytes+e.public_basis_amortized_bytes;
    rank=e.rank;cert=nan(height(v),1);
    actual=e.rank<e.dimension&e.m3_field_error<=.05&e.m3_control_deficit<=.05;
    assert(max(abs(measured./v.full_package_bytes-e.energy_only_payload_ratio))<2e-12);
   else
    v=P(P.model==mo&P.method==method&P.summary==kind,:);assert(height(v)==336,'Missing exact method or interface label in primary data.');
    measured=v.package_bytes+v.deployment_shared_basis_amortized_bytes;
    rank=v.rank;cert=double(v.rank<v.dimension&v.field_bound<=.05&v.control_bound<=.05);
    actual=v.rank<v.dimension&v.field_error<=.05&v.control_deficit<=.05;
    assert(max(abs(measured./v.full_package_bytes-v.payload_ratio))<2e-12);
   end
   assert(height(v)==336&&numel(unique(v.record_id))==336);
   R=v(:,{'record_id','model','fold_id','group_id','validation_block','family','samples','duration_s','dimension'});
   R.method=repmat(method,height(R),1);R.interface=repmat(kind,height(R),1);
   R.rank=rank;R.certified_compression=cert;R.actual_pass_compression=actual;
   R.measured_bytes=measured;R.full_bytes=v.full_package_bytes;R.zip_bytes=v.zip_package_bytes;
   R.structural48_bytes=v.nullspace_package_bytes;
   R.ratio_FULL=measured./R.full_bytes;R.ratio_ZIP=measured./R.zip_bytes;
   R.ratio_structural48=measured./R.structural48_bytes;
   R.bytes_per_second=measured./R.duration_s;R.retained_fraction=rank./R.dimension;
   if mo=="single6",assert(all(isnan(R.structural48_bytes)));else,assert(all(R.structural48_bytes>0));end
   parts{end+1}=R;
  end
 end
end
R=vertcat(parts{:});assert(height(R)==6720);
writetable(R,fullfile(out,'cost_selected_normalized.csv'));
sumrows={};keys=unique(R(:,{'model','method','interface'}),'rows');
for i=1:height(keys)
 v=R(R.model==keys.model(i)&R.method==keys.method(i)&R.interface==keys.interface(i),:);
 [g,gn]=findgroups(v.group_id);ng=accumarray(g,1);w=1./ng(g)/numel(gn);
 assert(numel(gn)==102&&numel(unique(v.validation_block))==17);
 s=table2struct(keys(i,:));s.records=height(v);s.groups=numel(gn);s.blocks=17;
 if keys.interface(i)=="energy_only",s.group_certified_compression=nan;else,s.group_certified_compression=mean(splitapply(@all,logical(v.certified_compression),g));end
 s.group_actual_pass_compression=mean(splitapply(@all,v.actual_pass_compression,g));
 for field=["ratio_FULL","ratio_ZIP","ratio_structural48","measured_bytes","bytes_per_second","retained_fraction","rank"]
  x=v.(field);
  if all(isnan(x)),mu=nan;med=nan;p95=nan;
  else,assert(all(isfinite(x)));mu=sum(w.*x);qq=weighted_quantile(x,w,[.5 .95]);med=qq(1);p95=qq(2);end
  s.(field+"_mean")=mu;s.(field+"_median")=med;s.(field+"_p95")=p95;
 end
 s.original_joint_utility=s.group_certified_compression>=.5&&s.ratio_FULL_median<=.75;
 s.structural48_denominator_sensitivity=s.group_certified_compression>=.5&&s.ratio_structural48_median<=.75;
 s.ZIP_denominator_sensitivity=s.group_certified_compression>=.5&&s.ratio_ZIP_median<=.75;
 sumrows{end+1}=s;
end
S=struct2table(vertcat(sumrows{:}));writetable(S,fullfile(out,'cost_summary.csv'));
crossparts={};crosssummaries={};
for method=["PCA","response_POD"]
 for kind=["axis","joint8","axis_anchor16","joint8_anchor16","energy_only"]
  a=R(R.model=="single6"&R.method==method&R.interface==kind,:);
  b=R(R.model=="multilevel54"&R.method==method&R.interface==kind,:);
  [ok,ix]=ismember(a.record_id,b.record_id);assert(all(ok));b=b(ix,:);
  assert(all(a.samples==b.samples)&all(a.duration_s==b.duration_s)&all(a.group_id==b.group_id));
  c=a(:,{'record_id','group_id','validation_block','family','samples','duration_s','method','interface'});
  c.bytes_single=a.measured_bytes;c.bytes_multi=b.measured_bytes;c.multi_to_single_bytes=b.measured_bytes./a.measured_bytes;
  c.rank_single=a.rank;c.rank_multi=b.rank;c.ratio_FULL_single=a.ratio_FULL;c.ratio_FULL_multi=b.ratio_FULL;
  c.full_multi_to_single=b.full_bytes./a.full_bytes;
  crossparts{end+1}=c;
  [g,gn]=findgroups(c.group_id);ng=accumarray(g,1);w=1./ng(g)/numel(gn);
  z=struct('method',method,'interface',kind,'records',height(c),'groups',numel(gn), ...
   'weighted_fraction_multi_bytes_smaller',sum(w.*(c.bytes_multi<c.bytes_single)), ...
   'multi_to_single_bytes_median',weighted_quantile(c.multi_to_single_bytes,w,.5), ...
   'full_multi_to_single_median',weighted_quantile(c.full_multi_to_single,w,.5));
  crosssummaries{end+1}=z;
 end
end
writetable(vertcat(crossparts{:}),fullfile(out,'cost_cross_model_pairs.csv'));
writetable(struct2table(vertcat(crosssummaries{:})),fullfile(out,'cost_cross_model_summary.csv'));
files=[string(source);string(energy);string([mfilename('fullpath') '.m'])];
hashes=arrayfun(@hashfile,files);writetable(table(files,hashes,'VariableNames',{'path','sha256'}),fullfile(out,'input_code_sha256.csv'));
execution=struct('status','EXECUTED_EXPLANATORY_COST_NORMALIZATION','started_utc',char(started), ...
 'completed_utc',char(datetime('now','TimeZone','UTC')),'actual_matlab',version, ...
 'elapsed_seconds',toc(timer),'records',height(R),'method_interface_model_combinations',height(S), ...
 'independent_archive_records',336,'groups',102,'condition_blocks',17, ...
 'rank_reselection',false,'formal_results_modified',false,'new_independent_test',false, ...
 'full_fallbacks_included',true,'same_grouped_deployment_allocation',true);
fid=fopen(fullfile(out,'execution_summary.json'),'w');fprintf(fid,'%s',jsonencode(execution,'PrettyPrint',true));fclose(fid);
disp(execution);
end
function q=weighted_quantile(x,w,p)
[x,ix]=sort(x(:));w=w(ix);c=cumsum(w)/sum(w);q=zeros(size(p));
for j=1:numel(p),ii=find(c>=p(j)-8*eps,1);if isempty(ii),ii=numel(x);end;q(j)=x(ii);end
end
function result=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),v=fread(fid,8*1024*1024,'*uint8');md.update(v);end
result=string(lower(reshape(dec2hex(typecast(md.digest(),'uint8'))',1,[])));
end
