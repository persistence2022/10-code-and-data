function summary=aggregate_archive(formalKey,projectRoot)
out=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(out));
if nargin<2,projectRoot=fileparts(stage);end
if nargin<1,formalKey="";end
maxNumCompThreads(1);began=tic;
cfg=jsondecode(fileread(fullfile(out,'aggregation_design_before_results.json')));
addendumFile=fullfile(out,'weighting_addendum_before_results.json');
addendum=jsondecode(fileread(addendumFile));
assert(addendum.records==342 && strcmp(addendum.A,'sum_i(n_i*T_i*J_i)/sum_i(n_i*T_i)') && strcmp(addendum.C,'sum_i(T_i*J_i)/sum_i(T_i)') && strcmp(addendum.B,'sum_i(J_i)/N'));
assert(strcmp(hashfile(fullfile(out,'aggregation_design_before_results.json')),addendum.design_sha256));
manifestFile=fullfile(out,'aggregation_manifest.csv');assert(strcmp(hashfile(manifestFile),cfg.aggregation_manifest_sha256));
assert(strcmp(cfg.aggregation_manifest_sha256,addendum.aggregation_manifest_sha256));
assert(strcmp(hashfile(fullfile(stage,'environment','confirmed_coordinate_alignment.json')),cfg.coordinate_confirmation_sha256));
options=detectImportOptions(manifestFile);options=setvartype(options,{'record_id','source_case','dlc','family','group_id','validation_block','matrix_sha256','is_diagnostic'},'string');
M=readtable(manifestFile,options);M.is_diagnostic=ismember(lower(M.is_diagnostic),["true","1"]);
assert(height(M)==342 && numel(unique(M.record_id))==342 && sum(M.is_diagnostic)==6);
models=["single6","multilevel54"];paths=strings(height(M),2);exists=false(height(M),2);
for im=1:2,for i=1:height(M),paths(i,im)=fullfile(stage,'cache','truth',models(im),M.record_id(i)+".mat");exists(i,im)=isfile(paths(i,im));end,end
availability=struct('checked_at',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
 'models',models,'expected_records_per_model',342,'existing_records_per_model',sum(exists,1), ...
 'missing_single6',M.record_id(~exists(:,1)),'missing_multilevel54',M.record_id(~exists(:,2)));
writejson(fullfile(out,'aggregation_cache_availability.json'),availability);
if ~all(exists,'all')
 summary=struct('status','AWAITING_COMPLETE_FORMAL_TRUTH_CACHES','cache_availability',availability);disp(summary);return
end
if strlength(string(formalKey))==0
 formalSummary=fullfile(stage,'results','latest_formal_run.json');
 assert(isfile(formalSummary),'Supply the explicit completed formal execution key, or finish the formal run first.');
 p=jsondecode(fileread(formalSummary));assert(strcmp(p.scope,'formal') && p.fold_model_pairs==34 && strlength(string(p.cache_key))==64);formalKey=string(p.cache_key);
end
inputAuditDir=fullfile(stage,'mechanics','input_cache_identity');
inputAuditFile=fullfile(inputAuditDir,'record_cache_identity_all.csv');
options=detectImportOptions(inputAuditFile);options=setvartype(options,{'record_id','raw_numeric_matrix_sha256','cache_file_sha256_after'},'string');K=readtable(inputAuditFile,options);
assert(height(K)==342 && numel(unique(K.record_id))==342);
if ismember('passed',K.Properties.VariableNames),assert(all(K.passed));end
assert(all(strlength(string(K.raw_numeric_matrix_sha256))==64) && all(strlength(string(K.cache_file_sha256_after))==64));
for i=1:height(M)
 k=K(K.record_id==M.record_id(i),:);assert(height(k)==1&&strcmp(k.raw_numeric_matrix_sha256,M.matrix_sha256(i)));
 assert(strcmp(hashfile(fullfile(stage,'cache','records',M.record_id(i)+".mat")),k.cache_file_sha256_after));
end
diary(fullfile(out,'aggregation_matlab.log'));cleanup=onCleanup(@()diary('off'));
modelPaths=[string(fullfile(projectRoot,'recovery','candidate_nominal_H_1p0m.csv')), ...
 string(fullfile(stage,'mechanics','multistation_operator_midpoint.mat'))];
modelHashes=[string(hashfile(modelPaths(1))),string(hashfile(modelPaths(2)))];
cacheModelHashes=modelHashes;
obs=readtable(fullfile(projectRoot,'recovery','candidate_observations_1p0m.csv'));
assert(height(obs)==5376);exponents=[3 5];N=height(M);P=height(obs);
allJ=zeros(P,2,N,2);provenance=cell(2*N,1);pp=0;largestRootConsistency=0;
for im=1:2
 for i=1:N
  loadResult=load(paths(i,im),'full');f=loadResult.full;
  assert(strcmp(string(f.record_id),M.record_id(i)) && strcmp(string(f.source_sha256),M.matrix_sha256(i)));
  if im==2 && i==1 && ~strcmp(string(f.H_sha256),modelHashes(im))
   cacheModelHashes(im)=pairedOperatorIdentity(modelPaths(im),modelHashes(im),string(f.H_sha256),string(formalKey));
  end
  assert(strcmp(string(f.H_sha256),cacheModelHashes(im)));
  expected=M.matrix_sha256(i)+":"+cacheModelHashes(im)+":"+string(formalKey);
  assert(strcmp(string(f.cache_key),expected),'Cache %s does not belong to the specified formal execution.',paths(i,im));
  assert(isequal(size(f.J),[P 2]) && all(isfinite(f.J),'all') && all(f.J>=0,'all'));
  assert(isequal(size(f.roots),[P 2]) && all(isfinite(f.roots),'all') && all(f.roots>=0,'all'));
  rootCheckByExponent=max(abs(f.roots.^exponents/M.duration_s(i)-f.J),[],1)./max(max(f.J,[],1),realmin);
  rootCheck=max(rootCheckByExponent);
  assert(rootCheck<1e-12);largestRootConsistency=max(largestRootConsistency,rootCheck);
  allJ(:,:,i,im)=f.J;pp=pp+1;
  provenance{pp}=struct('record_id',M.record_id(i),'model',models(im),'cache_file',paths(i,im), ...
   'cache_file_sha256',hashfile(paths(i,im)),'source_matrix_sha256',M.matrix_sha256(i), ...
   'H_sha256',cacheModelHashes(im),'formal_execution_key',string(formalKey), ...
   'roots_to_J_relative_difference',rootCheck,'original_full_compute_seconds',f.compute_seconds);
 end
 fprintf('AGGREGATION read %s %d caches; %.2fs\n',models(im),N,toc(began));
end
writetable(struct2table([provenance{:}]),fullfile(out,'truth_cache_provenance.csv'));
records=cell(N*2,1);rr=0;
for i=1:N,for mm=1:2
 single=allJ(:,mm,i,1);multi=allJ(:,mm,i,2);[peakS,pS]=max(single);[peakM,pM]=max(multi);
 assert(peakM>0);deficit=1-multi(pS)/peakM;memberDeficit=1-max(multi(obs.Member==obs.Member(pS)))/peakM;rr=rr+1;
 records{rr}=struct('record_id',M.record_id(i),'dlc',M.dlc(i),'wind_speed_label',M.wind_speed_label(i), ...
  'direction_label',M.direction_label(i),'is_diagnostic',M.is_diagnostic(i),'m',exponents(mm), ...
  'manufacturer_count_raw',M.manufacturer_count_raw(i),'duration_s',M.duration_s(i), ...
  'single_vs_multi_field_Linf',max(abs(single-multi))/peakM,'single_to_multi_peak_ratio',peakS/peakM, ...
  'single_selected_point',pS,'multi_selected_point',pM,'single_selected_member',obs.Member(pS), ...
  'multi_selected_member',obs.Member(pM),'same_control_point',pS==pM,'same_control_member',obs.Member(pS)==obs.Member(pM), ...
  'single_control_deficit_in_multi_field',deficit,'single_point_within_1e_minus10_of_multi_peak',deficit<=1e-10, ...
  'single_member_deficit_in_multi_field',memberDeficit,'single_member_within_1e_minus10_of_multi_peak',memberDeficit<=1e-10);
end,end
recordMetrics=struct2table([records{:}]);writetable(recordMetrics,fullfile(out,'all_record_recovery_metrics.csv'));
w=M.manufacturer_count_raw.*M.duration_s;E=sum(w);unitExposure=sum(M.duration_s);
cumulative=zeros(P,2,2);weightedRate=cumulative;unitCountRate=cumulative;equalRecordRate=cumulative;
for im=1:2
 cumulative(:,:,im)=sum(allJ(:,:,:,im).*reshape(w,1,1,N),3);
 weightedRate(:,:,im)=cumulative(:,:,im)/E;
 unitCountRate(:,:,im)=sum(allJ(:,:,:,im).*reshape(M.duration_s,1,1,N),3)/unitExposure;
 equalRecordRate(:,:,im)=mean(allJ(:,:,:,im),3);
end
controls=zeros(2,2);for im=1:2,for mm=1:2,[~,controls(mm,im)]=max(cumulative(:,mm,im));end,end
aggregateRows=cell(12,1);rr=0;scenarios=["manufacturer_relative_exposure","unit_occurrence_counts","equal_record_rate"];
for im=1:2,for mm=1:2,for scenario=1:3
 if scenario==1,field=weightedRate(:,mm,im);elseif scenario==2,field=unitCountRate(:,mm,im);else,field=equalRecordRate(:,mm,im);end
 if scenario==1,scenarioExposure=E;elseif scenario==2,scenarioExposure=unitExposure;else,scenarioExposure=NaN;end
 [peak,p]=max(field);rr=rr+1;aggregateRows{rr}=struct('model',models(im),'m',exponents(mm),'weighting_scenario',scenarios(scenario), ...
  'peak_rate',peak,'controlling_point',p,'controlling_member',obs.Member(p),'controlling_end',obs.End_1I_2J(p), ...
  'controlling_circumference_deg',obs.Angle_deg(p),'relative_exposure_s',scenarioExposure,'absolute_lifetime_inferred',false);
end,end,end
writetable(struct2table([aggregateRows{:}]),fullfile(out,'aggregate_control_points.csv'));
scenarioRows=cell(4,1);rr=0;
for im=1:2,for mm=1:2
 a=weightedRate(:,mm,im);b=equalRecordRate(:,mm,im);[pk,p]=max(a);[pkb,pb]=max(b);rr=rr+1;
 scenarioRows{rr}=struct('model',models(im),'m',exponents(mm), ...
  'equal_record_vs_manufacturer_field_Linf',max(abs(b-a))/pk,'equal_record_to_manufacturer_peak_ratio',pkb/pk, ...
  'manufacturer_control_point',p,'equal_record_control_point',pb,'manufacturer_control_member',obs.Member(p), ...
  'equal_record_control_member',obs.Member(pb),'equal_record_point_deficit_in_manufacturer_field',1-a(pb)/pk);
end,end
writetable(struct2table([scenarioRows{:}]),fullfile(out,'weighting_scenario_comparison.csv'));
countRows=cell(4,1);durationRows=cell(4,1);rr=0;
for im=1:2,for mm=1:2
 a=weightedRate(:,mm,im);b=equalRecordRate(:,mm,im);c=unitCountRate(:,mm,im);
 [pka,pa]=max(a);[pkb,pb]=max(b);[pkc,pc]=max(c);rr=rr+1;
 countRows{rr}=struct('model',models(im),'m',exponents(mm), ...
  'unit_count_vs_manufacturer_field_Linf',max(abs(c-a))/pka,'unit_count_to_manufacturer_peak_ratio',pkc/pka, ...
  'manufacturer_control_point',pa,'unit_count_control_point',pc,'manufacturer_control_member',obs.Member(pa), ...
  'unit_count_control_member',obs.Member(pc),'unit_count_point_deficit_in_manufacturer_field',1-a(pc)/pka);
 durationRows{rr}=struct('model',models(im),'m',exponents(mm), ...
  'equal_rate_vs_unit_count_field_Linf',max(abs(b-c))/pkc,'equal_rate_to_unit_count_peak_ratio',pkb/pkc, ...
  'unit_count_control_point',pc,'equal_rate_control_point',pb,'unit_count_control_member',obs.Member(pc), ...
  'equal_rate_control_member',obs.Member(pb),'equal_rate_point_deficit_in_unit_count_field',1-c(pb)/pkc);
end,end
writetable(struct2table([countRows{:}]),fullfile(out,'occurrence_count_only_comparison.csv'));
writetable(struct2table([durationRows{:}]),fullfile(out,'duration_weighting_comparison.csv'));
aggregateComparison=cell(2,1);
for mm=1:2
 a=cumulative(:,mm,2);b=cumulative(:,mm,1);[pk,p]=max(a);[pkb,pb]=max(b);
 aggregateComparison{mm}=struct('m',exponents(mm),'single_vs_multi_cumulative_field_Linf',max(abs(b-a))/pk, ...
  'single_to_multi_cumulative_peak_ratio',pkb/pk,'single_selected_point',pb,'multi_selected_point',p, ...
  'single_selected_member',obs.Member(pb),'multi_selected_member',obs.Member(p), ...
  'single_control_deficit_in_multi_cumulative_field',1-a(pb)/pk);
end
writetable(struct2table([aggregateComparison{:}]),fullfile(out,'cumulative_recovery_comparison.csv'));
family=unique(M.dlc,'stable');speedGroups=M.dlc+"_v"+string(M.wind_speed_label);speedNames=unique(speedGroups,'stable');
groupRows=cell(0,1);recordRows=cell(N*4,1);rg=0;rp=0;
for im=1:2,for mm=1:2
 commonPoint=controls(mm,2);
 for target=1:2
  if target==1,p=commonPoint;targetName="common_multilevel_aggregate_controller";else,p=controls(mm,im);targetName="own_aggregate_controller";end
  values=reshape(allJ(p,mm,:,im),N,1);dose=w.*values;den=sum(dose);assert(den>0);
  for kind=1:2
   if kind==1,groupNames=family;groupLabels=M.dlc;type="DLC";else,groupNames=speedNames;groupLabels=speedGroups;type="DLC_speed";end
   for g=1:numel(groupNames)
    use=groupLabels==groupNames(g);idx=find(use,1);rg=rg+1;
    if kind==1,speed=NaN;else,speed=M.wind_speed_label(idx);end
    groupRows{rg}=struct('model',models(im),'m',exponents(mm),'target_definition',targetName,'target_point',p, ...
     'target_member',obs.Member(p),'group_type',type,'group_label',groupNames(g),'dlc',M.dlc(idx),'wind_speed_label',speed, ...
     'records',sum(use),'relative_exposure_s',sum(w(use)),'exposure_fraction',sum(w(use))/E, ...
     'weighted_range_moment_contribution',sum(dose(use)),'range_moment_fraction',sum(dose(use))/den);
   end
  end
  if target==1
   for i=1:N,rp=rp+1;recordRows{rp}=struct('record_id',M.record_id(i),'dlc',M.dlc(i),'wind_speed_label',M.wind_speed_label(i), ...
    'model',models(im),'m',exponents(mm),'target_point',p,'target_member',obs.Member(p), ...
    'duration_s',M.duration_s(i),'manufacturer_count_raw',M.manufacturer_count_raw(i), ...
    'relative_exposure_s',w(i),'exposure_fraction',w(i)/E,'trajectory_range_moment',M.duration_s(i)*values(i), ...
    'trajectory_rate',values(i),'weighted_contribution',dose(i),'weighted_contribution_fraction',dose(i)/den, ...
    'equal_record_rate_contribution_fraction',values(i)/sum(values));end
  end
 end
end,end
writetable(struct2table([groupRows{:}]),fullfile(out,'condition_contributions.csv'));
writetable(struct2table([recordRows{:}]),fullfile(out,'record_contributions.csv'));
members=unique(obs.Member);memberRows=cell(numel(members)*12,1);rr=0;
for im=1:2,for mm=1:2,for scenario=1:3
 if scenario==1,field=weightedRate(:,mm,im);elseif scenario==2,field=unitCountRate(:,mm,im);else,field=equalRecordRate(:,mm,im);end
 for k=1:numel(members)
  use=obs.Member==members(k);rr=rr+1;memberRows{rr}=struct('model',models(im),'m',exponents(mm), ...
   'weighting_scenario',scenarios(scenario),'member',members(k),'maximum_member_rate',max(field(use)), ...
   'maximum_member_rate_over_field_peak',max(field(use))/max(field));
 end
end,end,end
writetable(struct2table([memberRows{:}]),fullfile(out,'member_aggregate_fields.csv'));
auditPoints=unique([1;1003;P;controls(:);cellfun(@(s)s.controlling_point,aggregateRows)]);
auditRows=cell(numel(auditPoints)*N*4,1);rr=0;
for im=1:2,for mm=1:2,for k=1:numel(auditPoints),for i=1:N
 p=auditPoints(k);rr=rr+1;auditRows{rr}=struct('record_id',M.record_id(i),'model',models(im),'m',exponents(mm), ...
  'point',p,'member',obs.Member(p),'manufacturer_count_raw',M.manufacturer_count_raw(i),'duration_s',M.duration_s(i), ...
  'source_cache_J',allJ(p,mm,i,im));
end,end,end,end
writetable(struct2table([auditRows{:}]),fullfile(out,'independent_arithmetic_source_values.csv'));
auditAggregate=cell(numel(auditPoints)*4,1);rr=0;
for im=1:2,for mm=1:2,for k=1:numel(auditPoints)
 p=auditPoints(k);rr=rr+1;auditAggregate{rr}=struct('model',models(im),'m',exponents(mm),'point',p, ...
  'cumulative',cumulative(p,mm,im),'weighted_rate',weightedRate(p,mm,im), ...
  'unit_count_rate',unitCountRate(p,mm,im),'equal_record_rate',equalRecordRate(p,mm,im));
end,end,end
writetable(struct2table([auditAggregate{:}]),fullfile(out,'independent_arithmetic_matlab_values.csv'));
save(fullfile(out,'aggregate_fields.mat'),'cumulative','weightedRate','unitCountRate','equalRecordRate','controls','E','unitExposure','w','M','obs','models','exponents','cfg','formalKey','-v7');
summary=struct('status','EXECUTED_FROM_COMPLETE_FORMAL_TRUTH_CACHES','actual_matlab',version,'formal_execution_key',string(formalKey), ...
 'records',N,'diagnostic_records',sum(M.is_diagnostic),'models',models,'truth_files',2*N,'field_points',P,'exponents',exponents, ...
 'record_metric_rows',height(recordMetrics),'relative_exposure_s',E,'unit_occurrence_exposure_s',unitExposure,'count_sum',sum(M.manufacturer_count_raw), ...
 'annual_or_lifetime_period_assigned',false,'full_response_recomputed',false,'largest_roots_to_J_relative_difference',largestRootConsistency, ...
 'manifest_sha256',hashfile(manifestFile),'weighting_addendum_sha256',hashfile(addendumFile), ...
 'weighting_scenarios',scenarios,'aggregation_code_sha256',hashfile(mfilename('fullpath')+".m"), ...
 'elapsed_seconds',toc(began));writejson(fullfile(out,'aggregation_run_summary.json'),summary);disp(summary);
end
function writejson(path,s),fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);end
function digest=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));hasher=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,8*1024*1024,'*uint8');hasher.update(typecast(b,'int8'));end
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end

function key=pairedOperatorIdentity(path,fileDigest,key,formalKey)
assert(fileDigest=="e8349f15ec3bdad36fc0ed96347077b645bf6f22f36074923729d6b05f22238c" && ...
 key=="24f97dc2d6d1c263c326bf858e8a56cf8bd3e3a974a66401d5d1864d000ec383" && ...
 formalKey=="9544a46e256393a8ec8f1619f541c30ebee1a86d39330be3d460522af195b88c", ...
 'The operator and truth cache do not form a recognized pair.');
op=load(path,'H');
assert(isa(op.H,'double') && isreal(op.H) && isequal(size(op.H),[5376 54]) && all(isfinite(op.H),'all'));
[~,~,endian]=computer;
if endian=='B',op.H=swapbytes(op.H);end
hasher=java.security.MessageDigest.getInstance('SHA-256');
hasher.update(typecast(op.H(:),'int8'));
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
assert(strcmp(digest,'28e4cd047a931c02c4b181cce622e969d9325771ffc58cdbd830ecad772ab8c7'), ...
 'The column-major double-precision recovery operator does not match the truth cache.');
end
