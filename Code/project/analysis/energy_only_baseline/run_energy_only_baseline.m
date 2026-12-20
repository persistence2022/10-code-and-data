function report=run_energy_only_baseline(runFolder)
here=fileparts(mfilename('fullpath'));stage=fileparts(here);addpath(here,fullfile(stage,'postprocess'));
if nargin<1
 pointer=jsondecode(fileread(fullfile(stage,'results','latest_formal_run.json')));
 runFolder=fullfile(stage,'results',pointer.run_label);
end
formal=jsondecode(fileread(fullfile(runFolder,'run_summary.json')));
assert(strcmp(formal.scope,'formal')&&formal.fold_model_pairs==34);
frozenPath=fullfile(stage,'config',[formal.run_label '_frozen_execution.json']);frozen=jsondecode(fileread(frozenPath));
assert(strcmp(frozen.cache_key,formal.cache_key));cfg=frozen.configuration;
assert(cfg.primary_exponent==3&&isequal(cfg.exponents(:)',[3 5])&&numel(cfg.models)==2&&numel(cfg.basis_methods)==2);
statFolder=fullfile(stage,'postprocess','results',formal.run_label);
stats=jsondecode(fileread(fullfile(statFolder,'statistics_run_summary.json')));
assert(strcmp(stats.run_label,formal.run_label)&&strcmp(stats.statistical_method,'grouped_statistics'));
assert(stats.records_per_combination==336&&stats.groups_per_combination==102&&stats.test_blocks==17);
statsManifestPath=fullfile(statFolder,'analysis_input_code_sha256.csv');
statsManifest=readtable(statsManifestPath,'TextType','string','Delimiter',',','VariableNamingRule','preserve');
keyRow=endsWith(statsManifest.path,string([formal.run_label '_frozen_execution.json']));
assert(sum(keyRow)==1&&strcmpi(statsManifest.sha256(keyRow),hashfile(frozenPath)),'Statistics frozen execution key does not match this run');
inputPath=fullfile(statFolder,'energy_calibrated_records_all_exponents.csv');
o=detectImportOptions(inputPath,'TextType','string','Delimiter',',','VariableNamingRule','preserve');
textnames=intersect({'record_id','model','method','summary','fold_id','role','group_id','validation_block','family','dlc','direction','analysis'},o.VariableNames);
o=setvartype(o,textnames,'string');E=readtable(inputPath,o);A=E(E.m==3,:);V5=E(E.m==5,:);
assert(height(A)==1344&&height(V5)==1344&&all(A.role=="test"));
output=fullfile(here,'results',formal.run_label);if ~isfolder(output),mkdir(output);end
code=dir(fullfile(here,'*.m'));source={struct('path',string(inputPath),'sha256',string(hashfile(inputPath))), ...
 struct('path',string(frozenPath),'sha256',string(hashfile(frozenPath))), ...
 struct('path',string(statsManifestPath),'sha256',string(hashfile(statsManifestPath))), ...
 struct('path',string(fullfile(here,'run_energy_only_baseline.m')),'sha256',string(hashfile(fullfile(here,'run_energy_only_baseline.m'))))};
signature=string(formal.cache_key)+"|"+string(hashfile(inputPath));
for j=1:numel(code)
 path=fullfile(code(j).folder,code(j).name);hh=hashfile(path);signature=signature+"|"+string(hh);
 source{end+1}=struct('path',string(path),'sha256',string(hh));
end
cachekey=hashtext(char(signature));rows=cell(height(A),1);began=tic;
recordHashes=containers.Map('KeyType','char','ValueType','char');
[g,~]=findgroups(A.model,A.fold_id,A.method);
for c=1:max(g)
 ix=find(g==c);first=A(ix(1),:);mo=char(first.model);fold=char(first.fold_id);method=char(first.method);
 publicPath=fullfile(runFolder,mo,fold,['public_' method '.mat']);S=load(publicPath,'public');B=S.public.B;
 publicInfo=dir(publicPath);publicHash=hashfile(publicPath);source{end+1}=struct('path',string(publicPath),'sha256',string(publicHash));
 anyCompressed=any(A.rank(ix)<A.dimension(ix));share=double(anyCompressed)*publicInfo.bytes/numel(ix);
 assert(all(abs(A.deployment_shared_basis_amortized_bytes(ix)-share)<1e-9));
 for h=1:numel(ix)
  i=ix(h);a=A(i,:);j5=find(V5.record_id==a.record_id&V5.model==a.model&V5.method==a.method);
  assert(numel(j5)==1&&a.rank==V5.rank(j5));b=V5(j5,:);
  recordPath=fullfile(stage,'cache','records',[char(a.record_id) '.mat']);
  if ~isKey(recordHashes,recordPath)
   recordHashes(recordPath)=hashfile(recordPath);
   source{end+1}=struct('path',string(recordPath),'sha256',string(recordHashes(recordPath)));
  end
  recordHash=recordHashes(recordPath);
  dependency=struct('version','energy_dependency','public_basis_sha256',publicHash,'record_cache_sha256',recordHash);
  checkpoint=fullfile(output,[mo '_' fold '_' method '_' char(a.record_id) '.mat']);
  [cachedRow,hit]=energy_checkpoint_read(checkpoint,cachekey,dependency);
  if hit,rows{i}=cachedRow;continue;end
  row=struct('record_id',a.record_id,'model',a.model,'method',a.method,'fold_id',a.fold_id, ...
   'group_id',a.group_id,'validation_block',a.validation_block,'family',a.family,'rank',a.rank,'dimension',a.dimension, ...
   'energy_threshold',a.energy_threshold,'public_basis_sha256',string(publicHash),'record_cache_sha256',string(recordHash), ...
   'm3_field_error',a.field_error,'m3_control_deficit',a.control_deficit, ...
   'm5_field_error',b.field_error,'m5_control_deficit',b.control_deficit, ...
   'axis_original_package_bytes',a.package_bytes,'axis_original_payload_ratio_raw',a.payload_ratio_raw, ...
   'axis_original_payload_ratio_deployment',a.payload_ratio,'axis_original_encoder_seconds',a.encoder_seconds, ...
   'axis_original_receiver_seconds',a.receiver_seconds,'axis_original_serialization_seconds',a.serialization_seconds, ...
   'full_package_bytes',a.full_package_bytes,'public_basis_bytes',double(anyCompressed)*publicInfo.bytes, ...
   'public_basis_amortized_bytes',share,'cohort_records',numel(ix),'full_fallback_reused',a.rank==a.dimension, ...
   'energy_only_package_bytes',nan,'energy_only_payload_ratio',nan,'source_transform_seconds',0, ...
   'source_record_read_seconds',0,'package_write_seconds',nan,'package_read_seconds',nan,'readback_verified',false, ...
   'prediction_source',"shared_formal_axis_prediction_same_rank",'energy_only_receiver_seconds',nan);
  if a.rank==a.dimension
   row.energy_only_package_bytes=a.full_package_bytes;row.package_write_seconds=a.full_serialization_seconds;
  else
   if strcmp(mo,'single6'),qname='q';muname='mu';else,qname='q_multi';muname='mu_multi';end
   t=tic;
   record=load(recordPath,qname,muname,'T','dt','t0','record_id','record_sha256');row.source_record_read_seconds=toc(t);
   qraw=record.(qname);mu=record.(muname);q=qraw-mu;[N,d]=size(q);
   envelope=struct('version','cycle_packet ','record_id',char(a.record_id),'model',mo,'fold_id',fold, ...
    'H_sha256',S.public.H_sha256,'execution_sha256',formal.cache_key,'samples',N,'channels',d, ...
    'time0_s',record.t0,'step_s',record.dt,'duration_s',record.T,'mean_source_components',mu, ...
    'source_matrix_sha256',record.record_sha256,'stress_units','MPa','target_exponents',[3 5], ...
    'centering','record mean removed; additive constants do not change range target', ...
    'basis_method',method,'public_basis_sha256',publicHash);
   [measured,~]=energy_only_measure(q,B,a.rank,envelope,fullfile(output,'measurement_wire.mat'));
   row.energy_only_package_bytes=measured.bytes;row.source_transform_seconds=measured.transform_seconds;
   row.package_write_seconds=measured.write_seconds;row.package_read_seconds=measured.read_seconds;row.readback_verified=measured.readback_verified;
  end
  row.energy_only_payload_ratio=(row.energy_only_package_bytes+share)/a.full_package_bytes;
  cache_key=cachekey;save(checkpoint,'row','cache_key','dependency','-v7');rows{i}=row;
 end
 fprintf('Energy-only cost %s %s %s: %d records measured or reused\n',mo,fold,method,numel(ix));
end
R=struct2table([rows{:}]);assert(height(R)==1344);writetable(R,fullfile(output,'energy_only_records.csv'));
summary={};[gg,model,method]=findgroups(R.model,R.method);
for j=1:max(gg)
 a=R(gg==j,:);assert(height(a)==336&&numel(unique(a.group_id))==102&&numel(unique(a.validation_block))==17);
 [gi,gn]=findgroups(a.group_id);ng=accumarray(gi,1);w=1./ng(gi)/numel(gn);
 s=struct('model',model(j),'method',method(j),'records',height(a),'groups',numel(gn),'blocks',17, ...
  'compressed_records',sum(a.rank<a.dimension),'full_fallbacks',sum(a.full_fallback_reused), ...
  'shared_prediction_errors',true,'independent_energy_receiver_measured',false);
 names={'energy_only_payload_ratio','axis_original_payload_ratio_deployment','source_transform_seconds','package_write_seconds','package_read_seconds'};
 for z=1:numel(names)
  name=names{z};v=a.(name);valid=isfinite(v);ww=w(valid);vv=v(valid);
  if any(valid),qq=pp_weighted_quantile(vv,ww,[.5 .95]);avg=sum(vv.*ww)/sum(ww);else,qq=[nan nan];avg=nan;end
  s.([name '_weighted_median'])=qq(1);s.([name '_weighted_p95'])=qq(2);s.([name '_weighted_mean'])=avg;
  s.([name '_measured_records'])=sum(valid);
 end
 s.max_m3_field_error=max(a.m3_field_error);s.max_m3_control_deficit=max(a.m3_control_deficit);
 s.max_m5_field_error=max(a.m5_field_error);s.max_m5_control_deficit=max(a.m5_control_deficit);
 summary{end+1}=s;
end
writetable(struct2table([summary{:}]),fullfile(output,'energy_only_summary.csv'));
writetable(struct2table([source{:}]),fullfile(output,'input_code_sha256.csv'));
report=struct('status','EXECUTED_COMPLETE_ENERGY_ONLY_COST_SUPPLEMENT','cost_schema','energy_only','actual_matlab',version, ...
 'run_label',formal.run_label,'cache_key',cachekey,'records',height(R),'combinations',4,'elapsed_seconds',toc(began), ...
 'measured_compressed_packets',sum(R.readback_verified),'full_fallback_reused',sum(R.full_fallback_reused), ...
 'point_prediction_errors','shared formal axis point prediction at identical frozen rank', ...
 'receiver_rainflow_reexecuted',false,'output',output, ...
 'checkpoint_dependencies','actual public basis and prepared record file SHA256; record hashes memoized once per invocation');
writejson(fullfile(output,'execution_summary.json'),report);writejson(fullfile(here,'latest_run.json'),report);
disp(jsonencode(report,'PrettyPrint',true));
end
function h=hashfile(path)
f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');while ~feof(f),md.update(fread(f,1048576,'*uint8'));end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function h=hashtext(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(s,'UTF-8'));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function writejson(path,s)
f=fopen(path,'w','n','UTF-8');fprintf(f,'%s',jsonencode(s,'PrettyPrint',true));fclose(f);
end
