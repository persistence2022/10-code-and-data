function report=run_formal_statistics(runFolder)
here=fileparts(mfilename('fullpath'));addpath(here);stage=fileparts(here);
if nargin<1
 latest=jsondecode(fileread(fullfile(stage,'results','latest_formal_run.json')));
 runFolder=fullfile(stage,'results',latest.run_label);
end
assert(isfile(fullfile(runFolder,'run_summary.json')),'Formal run incomplete: missing final summary.');
execution=jsondecode(fileread(fullfile(runFolder,'run_summary.json')));assert(strcmp(execution.scope,'formal')&&execution.fold_model_pairs==34);
frozenPath=fullfile(stage,'config',[execution.run_label '_frozen_execution.json']);
frozen=jsondecode(fileread(frozenPath));assert(strcmp(frozen.cache_key,execution.cache_key));cfg=frozen.configuration;
assert(cfg.primary_exponent==3&&cfg.bootstrap_replicates==2000&&cfg.random_seed==20261017);
output=fullfile(here,'results',execution.run_label);if ~isfolder(output),mkdir(output);end
sourceRows={struct('path',string(frozenPath),'sha256',string(hashfile(frozenPath))), ...
 struct('path',string(fullfile(runFolder,'run_summary.json')),'sha256',string(hashfile(fullfile(runFolder,'run_summary.json'))))};
allT={};storedS={};energyS={};loadedM5={};
for mo=string(cfg.models(:))'
 files=dir(fullfile(runFolder,char(mo),'*','test_metrics.csv'));assert(numel(files)==17);
 for f=1:numel(files)
  folder=files(f).folder;metricsPath=fullfile(folder,files(f).name);
  T=readmetrics(metricsPath);S=readmetrics(fullfile(folder,'test_selected_m3.csv'));
  E=readmetrics(fullfile(folder,'energy_calibration_decisions.csv'));
  M5=readmetrics(fullfile(folder,'test_selected_m5_reselected.csv'));
  assert(all(T.role=="test")&&numel(unique(T.fold_id))==1&&all(T.validation_block==T.fold_id));
  assert(all(T.model==mo));allT{end+1}=T;storedS{end+1}=S;loadedM5{end+1}=M5;
  for method=string(cfg.basis_methods(:))'
   a=pp_energy_rank(T,E,method,3);energyS{end+1}=a;
  end
  paths={metricsPath,fullfile(folder,'test_selected_m3.csv'),fullfile(folder,'test_selected_m5_reselected.csv'),fullfile(folder,'energy_calibration_decisions.csv'),fullfile(folder,'calibration_freeze_before_test.json')};
  freeze=jsondecode(fileread(paths{5}));assert(~freeze.test_results_used);
  for j=1:numel(paths),sourceRows{end+1}=struct('path',string(paths{j}),'sha256',string(hashfile(paths{j})));end
 end
end
T=vertcat(allT{:});saved=vertcat(storedS{:});m5saved=vertcat(loadedM5{:});energy=vertcat(energyS{:});
assert(all(~isnan(T.field_error))&&all(~isnan(T.control_deficit))&&all(isfinite(T.payload_ratio)));
base=T(T.model==string(cfg.models{1})&T.method=="PCA"&T.summary=="axis"&T.rank==1&T.m==3,:);
assert(height(base)==336&&numel(unique(base.record_id))==336&&numel(unique(base.group_id))==102);
blockTable=unique(base(:,{'validation_block','family'}),'rows');blockTable=sortrows(blockTable,'validation_block');
assert(height(blockTable)==17);[fi,~]=findgroups(blockTable.family);assert(isequal(sort(accumarray(fi,1))',[3 5 9]));
blocks=blockTable.validation_block;R=2000;rng(20261017,'twister');strat=zeros(R,17);unstrat=zeros(R,17);
for b=1:R
 for family=unique(fi)'
  ix=find(fi==family);draw=ix(randi(numel(ix),numel(ix),1));strat(b,:)=strat(b,:)+accumarray(draw,1,[17 1])';
 end
 draw=randi(17,17,1);unstrat(b,:)=accumarray(draw,1,[17 1])';
end
save(fullfile(output,'bootstrap_draws.mat'),'strat','unstrat','blockTable','-v7');
sumRows={};groupTables={};selectedRows={};ciRows={};bootCache={};verification={};looTables={};looRanges={};
for mo=string(cfg.models(:))'
 for method=string(cfg.basis_methods(:))'
  for mode=string(cfg.summary_modes(:))'
   V=T(T.model==mo&T.method==method&T.summary==mode,:);
   assert(numel(unique(V.record_id))==336&&numel(unique(V.group_id))==102);
   A=pp_select_rank(V(V.m==3,:),.05);assert(height(A)==336);
   ss=saved(saved.model==mo&saved.method==method&saved.summary==mode,:);assert_match(A,ss);
   B=pp_same_rank(A,V,5);C=pp_select_rank(V(V.m==5,:),.05);
   cs=m5saved(m5saved.model==mo&m5saved.method==method&m5saved.summary==mode,:);assert_match(C,cs);
   A=pp_deployment_payload(A,V);B=pp_deployment_payload(B,V);C=pp_deployment_payload(C,V);
   variants={A,B,C};labels=["m3_primary","m5_at_m3_rank","m5_reselected"];
   for j=1:3
    [s,g]=pp_describe(variants{j},.05,true);s=identify(s,mo,method,mode,labels(j),.05,variants{j}.m(1));sumRows{end+1}=s;
    v=variants{j};v.analysis= repmat(labels(j),height(v),1);v.tolerance=repmat(.05,height(v),1);selectedRows{end+1}=v;
    g.model=repmat(mo,height(g),1);g.method=repmat(method,height(g),1);g.summary=repmat(mode,height(g),1);g.analysis=repmat(labels(j),height(g),1);g.tolerance=repmat(.05,height(g),1);groupTables{end+1}=g;
   end
   for tol=cfg.tolerance_sensitivities(:)'
    Vtol=pp_select_rank(V(V.m==3,:),tol);Vtol=pp_deployment_payload(Vtol,V);[s,~]=pp_describe(Vtol,tol,true);
    sumRows{end+1}=identify(s,mo,method,mode,"m3_tolerance_sensitivity",tol,3);
    Vtol.analysis=repmat("m3_tolerance_sensitivity",height(Vtol),1);Vtol.tolerance=repmat(tol,height(Vtol),1);selectedRows{end+1}=Vtol;
   end
   boots={};for scheme=1:2
    draws=strat;if scheme==2,draws=unstrat;end
    [bt,pt]=pp_bootstrap(A,blocks,draws,.05);boots{scheme}=bt;
    labelsCI=["group_certified_compression_rate","weighted_median_payload"];
    for j=1:2,ciRows{end+1}=cirow(mo,method,mode,"",scheme,labelsCI(j),pt(j),bt(:,j));end
   end
   bootCache{end+1}=struct('model',mo,'method',method,'summary',mode,'bootstrap',{boots},'point',pt);
   [ld,lr]=pp_leave_one_block_out(A,blocks,.05);
   ld.model=repmat(mo,height(ld),1);ld.method=repmat(method,height(ld),1);ld.summary=repmat(mode,height(ld),1);
   ld.analysis=repmat("m3_primary",height(ld),1);ld.tolerance=repmat(.05,height(ld),1);looTables{end+1}=ld;
   looRanges{end+1}=identify(lr,mo,method,mode,"m3_primary",.05,3);
   verification{end+1}=struct('model',mo,'method',method,'summary',mode,'all_rank_rows',height(V), ...
    'interval_violations_above_tolerance',sum(V.max_interval_violation>cfg.verification_violation_tolerance_relative_peak), ...
    'bound_violations_above_tolerance',sum(V.bound_violation>cfg.verification_violation_tolerance_relative_peak), ...
    'set_violations',sum(V.set_violation),'max_interval_violation',max(V.max_interval_violation), ...
    'max_decision_bound_violation',max(V.bound_violation),'max_numeric_root_budget_relative_peak',max(V.numeric_root_budget_relative_peak));
  end
 end
end
energyCorrected={};energyAll={};
for mo=string(cfg.models(:))'
 for method=string(cfg.basis_methods(:))'
  A=energy(energy.model==mo&energy.method==method,:);assert(height(A)==336);
  B=pp_same_rank(A,T,5);B.energy_threshold=A.energy_threshold;
  A=pp_deployment_payload(A,T);B=pp_deployment_payload(B,T);vv={A,B};energyCorrected{end+1}=A;
  for j=1:2
   [s,~]=pp_describe(vv{j},.05,false);label="energy_m3";if j==2,label="energy_m5_at_same_rank";end
   sumRows{end+1}=identify(s,mo,method,"calibrated_energy",label,.05,vv{j}.m(1));
   v=vv{j};v.analysis=repmat(label,height(v),1);v.tolerance=repmat(.05,height(v),1);energyAll{end+1}=v;
  end
 end
end
pairs=["joint8","axis";"axis_anchor16","axis";"joint8_anchor16","joint8";"joint8_anchor16","axis_anchor16"];
for mo=string(cfg.models(:))'
 for method=string(cfg.basis_methods(:))'
  for p=1:size(pairs,1)
   a=lookup(bootCache,mo,method,pairs(p,1));b=lookup(bootCache,mo,method,pairs(p,2));
   ciRows=[ciRows,difference_rows(a,b,method,pairs(p,1),pairs(p,2))];
  end
 end
 for mode=string(cfg.summary_modes(:))'
  a=lookup(bootCache,mo,"response_POD",mode);b=lookup(bootCache,mo,"PCA",mode);
  ciRows=[ciRows,difference_rows(a,b,"response_POD_minus_PCA",mode,"same_summary_PCA")];
 end
end
summary=struct2table([sumRows{:}]);confidence=struct2table([ciRows{:}]);verify=struct2table([verification{:}]);
assert(~any(verify.interval_violations_above_tolerance|verify.bound_violations_above_tolerance|verify.set_violations));
writetable(summary,fullfile(output,'method_summary_all_views.csv'));writetable(confidence,fullfile(output,'paired_block_bootstrap_ci.csv'));
writetable(verify,fullfile(output,'formal_numerical_verification.csv'));
writetable(vertcat(selectedRows{:}),fullfile(output,'selected_records_primary_sensitivity.csv'));
writetable(vertcat(groupTables{:}),fullfile(output,'group_outcomes_primary_m5.csv'));
writetable(vertcat(energyCorrected{:}),fullfile(output,'energy_calibrated_records_m3.csv'));
writetable(vertcat(energyAll{:}),fullfile(output,'energy_calibrated_records_all_exponents.csv'));
writetable(vertcat(looTables{:}),fullfile(output,'leave_one_block_out_m3.csv'));
writetable(struct2table([looRanges{:}]),fullfile(output,'leave_one_block_out_ranges_m3.csv'));
baselines={};
for mo=string(cfg.models(:))'
 a=base;if mo~=string(cfg.models{1}),a=T(T.model==mo&T.method=="PCA"&T.summary=="axis"&T.rank==1&T.m==3,:);end
 [~,~,w]=pp_describe(a,.05,true);
 ratios={ones(height(a),1),a.zip_package_bytes./a.full_package_bytes,a.rf_field_package_bytes./a.full_package_bytes};
 names=["FULL","FULL_ZIP","RF_FIELD_exact_fixed_H_m3m5"];
 for j=1:3,q=pp_weighted_quantile(ratios{j},w,[.5 .95]);baselines{end+1}=struct('model',mo,'baseline',names(j), ...
  'records',height(a),'weighted_mean_ratio',sum(w.*ratios{j}),'weighted_median_ratio',q(1),'weighted_p95_ratio',q(2), ...
  'max_nullspace_field_bound',nan);end
 if ismember('nullspace_payload_ratio',a.Properties.VariableNames)&&all(isfinite(a.nullspace_payload_ratio))
  q=pp_weighted_quantile(a.nullspace_payload_ratio,w,[.5 .95]);
  baselines{end+1}=struct('model',mo,'baseline',"known_operator_response_nullspace", ...
   'records',height(a),'weighted_mean_ratio',sum(w.*a.nullspace_payload_ratio),'weighted_median_ratio',q(1), ...
   'weighted_p95_ratio',q(2),'max_nullspace_field_bound',max(a.nullspace_field_bound));
 end
end
writetable(struct2table([baselines{:}]),fullfile(output,'storage_baselines.csv'));
sourceRows{end+1}=struct('path',string(fullfile(here,'run_formal_statistics.m')),'sha256',string(hashfile(fullfile(here,'run_formal_statistics.m'))));
code=dir(fullfile(here,'*.m'));for j=1:numel(code),path=fullfile(code(j).folder,code(j).name);sourceRows{end+1}=struct('path',string(path),'sha256',string(hashfile(path)));end
writetable(struct2table([sourceRows{:}]),fullfile(output,'analysis_input_code_sha256.csv'));
save(fullfile(output,'bootstrap_method_results.mat'),'bootCache','-v7');
report=struct('status','EXECUTED_COMPLETE_FORMAL_STATISTICS','actual_matlab',version,'run_label',execution.run_label, ...
 'statistical_method','grouped_statistics', ...
 'models',2,'basis_methods',2,'summary_modes',4,'records_per_combination',336,'groups_per_combination',102, ...
 'test_blocks',17,'bootstrap_replicates_per_scheme',2000,'bootstrap_schemes',2,'seed',20261017, ...
 'main_summary_rows',height(summary),'confidence_rows',height(confidence),'formal_verification_rows',height(verify), ...
 'leave_one_block_out_rows',sum(cellfun(@height,looTables)),'leave_one_block_out_combinations',numel(looRanges), ...
 'plan_sha256',hashfile(fullfile(here,'run_formal_statistics.m')),'source_run',runFolder);
writejson(fullfile(output,'statistics_run_summary.json'),report);writejson(fullfile(here,'latest_statistics_run.json'),report);
fid=fopen(fullfile(output,'statistical_interpretation.md'),'w','n','UTF-8');fprintf(fid,'# 正式统计解释\n\n所有16个模型/基底/摘要组合完整展示。m3主选阶、m5同阶和m5重选分别列于analysis字段。组等权、组内记录等权；bootstrap按完整工况block配对重采样。置信区间描述既有归档block构成的重采样变动。\n\n主实用性仅按组认证率≥0.5及加权中位payload≤0.75共同判断。calibrated_energy的实际成功不等同部署证书；RF_FIELD仅面向已固定H和两个指数的目标。grouped_statistics在读取正式结果前修正公共B摊销：每fold/方法/摘要/选择规则的部署cohort只要有一个压缩记录，全部N_test记录均分一次B文件字节；全FULL cohort不收B。主payload_ratio、CI和utility采用修正值；payload_ratio_raw保留源行数值。\n\n预定17块逐一留出描述敏感性覆盖全部16组合，不重新拟合或选阶。bootstrap和留一块分析均保留原部署cohort成本，整块重复/删除对应完整cohort重复/删除。\n\n成本为共享m3/m5的数值模块测时，不能把两个指数行耗时相加；接收端模块和不含公共G初始化、文件读回或网络。STRUCTURAL48列为经FULL评分的上界，不是实测重构误差。\n\n本次正式核验总表包含所有rank/m/摘要行，未删除不利结果。主要统计表及配对CI均保留完整方法集合。\n');fclose(fid);
end
function T=readmetrics(path)
o=detectImportOptions(path,'TextType','string');names=intersect({'record_id','model','fold_id','role','group_id','validation_block','family','dlc','direction','method','summary'},o.VariableNames);o=setvartype(o,names,'string');T=readtable(path,o);
for name={'selected','certified','actual_pass','set_violation'}
 if ismember(name{1},T.Properties.VariableNames)&&~isnumeric(T.(name{1}))&&~islogical(T.(name{1})),T.(name{1})=ismember(lower(string(T.(name{1}))),["true","1"]);end
end
end
function assert_match(A,B)
[ok,ix]=ismember(A.record_id,B.record_id);assert(all(ok)&&height(A)==height(B)&&numel(unique(B.record_id))==height(B));assert(all(A.rank==B.rank(ix)));
end
function s=identify(s,model,method,summary,analysis,tol,m)
s.model=model;s.method=method;s.summary=summary;s.analysis=analysis;s.tolerance=tol;s.m=m;
end
function c=cirow(model,method,summary,reference,scheme,metric,estimate,values)
q=linearpercentile(values,[.025 .975]);schemes=["family_stratified","unstratified"];
c=struct('model',model,'method',method,'summary',summary,'reference',reference,'scheme',schemes(scheme),'metric',metric,'estimate',estimate,'ci_low',q(1),'ci_high',q(2),'replicates',numel(values));
end
function rows=difference_rows(a,b,method,summary,reference)
rows={};labels=["group_certified_compression_rate_difference","weighted_median_payload_difference"];
for scheme=1:2,for j=1:2,rows{end+1}=cirow(a.model,method,summary,reference,scheme,labels(j),a.point(j)-b.point(j),a.bootstrap{scheme}(:,j)-b.bootstrap{scheme}(:,j));end,end
end
function x=lookup(all,model,method,summary)
ix=find(cellfun(@(x)x.model==model&&x.method==method&&x.summary==summary,all));assert(numel(ix)==1);x=all{ix};
end
function q=linearpercentile(v,p)
v=sort(v(:));a=1+(numel(v)-1)*p;l=floor(a);u=ceil(a);q=v(l)'.*(u-a)+v(u)'.*(a-l);same=l==u;q(same)=v(l(same));
end
function h=hashfile(path)
f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');while ~feof(f),md.update(fread(f,1048576,'*uint8'));end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
function writejson(path,s)
f=fopen(path,'w','n','UTF-8');fprintf(f,'%s',jsonencode(s,'PrettyPrint',true));fclose(f);
end
