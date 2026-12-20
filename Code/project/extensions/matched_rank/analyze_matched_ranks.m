function analyze_matched_ranks(analysis)
here=fileparts(mfilename('fullpath')); if nargin==0,analysis=fullfile(fileparts(fileparts(here)),'analysis');end
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
tic0=tic;run='evaluation';files=dir(fullfile(analysis,'results',run,'*','*','test_metrics.csv'));
assert(numel(files)==34);parts=cell(34,1);paths=strings(34,1);sha=paths;
for i=1:34,paths(i)=fullfile(files(i).folder,files(i).name);sha(i)=hashfile(paths(i));parts{i}=readtable(paths(i),'Delimiter',',','TextType','string','VariableNamingRule','preserve');end
T=vertcat(parts{:});assert(height(T)==118272);assert(all(T.role=="test"));
models=["single6","multilevel54"];methods=["PCA","response_POD"];summaries=["axis","joint8","axis_anchor16","joint8_anchor16"];
edges=[1 2;1 3;1 4;2 4;3 4];key=@(X)X.record_id+"|"+X.model+"|"+X.method+"|"+X.fold_id+"|"+string(X.rank)+"|"+string(X.m);
fields={'field_error','control_deficit','peak_bias','selected_point','true_peak','predicted_peak','response_energy_loss','actual_pass'};
predChecks=0;checks=cell(0,1);pairRows=cell(0,1);rankRows=cell(0,1);scopeRows=cell(0,1);
for a=1:2,for b=1:2
 U=T(T.model==models(a)&T.method==methods(b),:);A=U(U.summary=="axis",:);assert(numel(unique(key(A)))==height(A));
 for e=1:5
  X=U(U.summary==summaries(edges(e,1)),:);Y=U(U.summary==summaries(edges(e,2)),:);[ok,ix]=ismember(key(X),key(Y));assert(all(ok));Y=Y(ix,:);
  eq=true(height(X),1);for f=1:numel(fields),eq=eq&(X.(fields{f})==Y.(fields{f}));end;assert(all(eq));predChecks=predChecks+height(X);
  for m=[3 5]
   q=X.m==m;P=X(q,:);Q=Y(q,:);tol=1e-10;
   fb=ordered(Q.field_bound,P.field_bound,tol);cb=ordered(Q.control_bound,P.control_bound,tol);
   pl=ordered(P.peak_lower,Q.peak_lower,tol);pu=ordered(Q.peak_upper,P.peak_upper,tol);
   inn=Q.inner_count>=P.inner_count;ou=Q.outer_count<=P.outer_count;
   assert(all(fb&cb&pl&pu&inn&ou),'Information monotonicity failed');
   z=struct('model',models(a),'method',methods(b),'from',summaries(edges(e,1)),'to',summaries(edges(e,2)),'m',m,'matched_rows',height(P),'prediction_identical_rows',height(P),'field_bound_violations',sum(~fb),'control_bound_violations',sum(~cb),'peak_interval_violations',sum(~(pl&pu)),'set_cardinality_violations',sum(~(inn&ou)),'strict_field_improvement_rows',sum(Q.field_bound<P.field_bound-1e-10.*max(1,abs(P.field_bound))),'strict_control_improvement_rows',sum(Q.control_bound<P.control_bound-1e-10.*max(1,abs(P.control_bound))));
   checks{end+1}=z;
  end
 end
 axis3=selectrank(A(A.m==3,:));
 for s=1:4
  V=U(U.summary==summaries(s),:);own3=selectrank(V(V.m==3,:));own5=selectrank(V(V.m==5,:));
  [ok,j]=ismember(own3.record_id,axis3.record_id);assert(all(ok));R=axis3(j,:);
  fixed5=matchrank(V,own3.record_id,R.rank,5);self5=matchrank(V,own3.record_id,own3.rank,5);
  assert(all(own3.rank<=R.rank));
  for i=1:height(own3)
   w=struct('record_id',own3.record_id(i),'model',models(a),'method',methods(b),'summary',summaries(s),'group_id',own3.group_id(i),'validation_block',own3.validation_block(i),'axis_m3_rank',R.rank(i),'own_m3_rank',own3.rank(i),'own_m5_rank',own5.rank(i),'m5_fixed_axis_rank_certified',fixed5.certified(i),'m5_own_m3_rank_certified',self5.certified(i),'m5_reselected_certified',own5.certified(i),'m5_fixed_axis_rank_field_bound',fixed5.field_bound(i),'m5_own_m3_rank_field_bound',self5.field_bound(i),'m5_fixed_axis_rank_control_bound',fixed5.control_bound(i),'m5_own_m3_rank_control_bound',self5.control_bound(i),'m5_fixed_axis_rank_field_error',fixed5.field_error(i),'m5_own_m3_rank_field_error',self5.field_error(i),'rank_reduction',R.rank(i)-own3.rank(i));
   rankRows{end+1}=w;
  end
  z=struct('model',models(a),'method',methods(b),'summary',summaries(s),'records',height(own3),'groups',numel(unique(own3.group_id)),'m5_fixed_axis_rank_group_certification',grouppass(fixed5),'m5_own_m3_rank_group_certification',grouppass(self5),'m5_reselected_group_certification',grouppass(own5),'mean_axis_m3_rank',groupmean(R.rank,R.group_id),'mean_own_m3_rank',groupmean(own3.rank,own3.group_id),'mean_own_m5_rank',groupmean(own5.rank,own5.group_id),'records_with_rank_reduction',sum(own3.rank<R.rank),'records_with_certification_lost_after_rank_reduction',sum(fixed5.certified&~self5.certified),'records_with_certification_gained_after_rank_reduction',sum(~fixed5.certified&self5.certified));scopeRows{end+1}=z;
 end
end,end
C=struct2table([checks{:}]);S=struct2table([scopeRows{:}]);R=struct2table([rankRows{:}]);
writetable(C,fullfile(out,'same_rank_information_order.csv'));writetable(S,fullfile(out,'exponent_rank_confound_summary.csv'));writetable(R,fullfile(out,'exponent_rank_confound_records.csv'));
U=unique(T(:,{'record_id','model','group_id','validation_block','family','dlc','wind_speed','direction'}),'rows');writetable(U,fullfile(out,'record_group_block_inventory.csv'));
pointRows=cell(0,1);cfiles=dir(fullfile(analysis,'cache','cases',run,'*','*','test','*.mat'));assert(numel(cfiles)==672);
cachePaths=strings(numel(cfiles),1);cacheSHA=cachePaths;
for z=1:numel(cfiles)
 path=fullfile(cfiles(z).folder,cfiles(z).name);v=load(path,'result');v=v.result;cachePaths(z)=path;cacheSHA(z)=hashfile(path);
 for b=1:2,for e=1:5
  x=v.selected_fields{b,edges(e,1)};y=v.selected_fields{b,edges(e,2)};if x.rank~=y.rank,continue;end
  assert(isequal(x.predJ,y.predJ)&&isequal(x.selected_index,y.selected_index));
  lo=ordered(x.lower,y.lower,1e-10);hi=ordered(y.upper,x.upper,1e-10);
  inner=~x.inner|y.inner;outer=~y.outer|x.outer;
  assert(all(lo&hi,'all')&&all(inner&outer,'all'));
  row=struct('record_id',string(v.record_id),'cache_path',string(path),'method',methods(b),'from',summaries(edges(e,1)),'to',summaries(edges(e,2)),'rank',x.rank,'points_exponents',numel(x.lower),'lower_violations',sum(~lo,'all'),'upper_violations',sum(~hi,'all'),'inner_membership_violations',sum(~inner,'all'),'outer_membership_violations',sum(~outer,'all'),'prediction_identical',true);pointRows{end+1}=row;
 end,end
end
P=struct2table([pointRows{:}]);writetable(P,fullfile(out,'saved_pointwise_equal_rank_audit.csv'));
paths=[paths;cachePaths];sha=[sha;cacheSHA];writetable(table(paths,sha,'VariableNames',{'path','sha256'}),fullfile(out,'source_sha256.csv'));
report=struct('status','PASS_MATCHED_RANK_AND_POINTWISE_AUDIT','analysis_role','post-analysis explanatory archive reanalysis','matlab_version',version,'rows',height(T),'matched_pair_rows',predChecks,'pointwise_matched_pairs',height(P),'point_exponent_checks',sum(P.points_exponents),'source_files',numel(paths),'elapsed_seconds',toc(tic0),'script_sha256',hashfile([mfilename('fullpath') '.m']),'registration_sha256',hashfile(fullfile(here,'analyze_matched_ranks.m')));
fid=fopen(fullfile(out,'matlab_execution.json'),'w');fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));fclose(fid);disp(report);
end
function y=ordered(a,b,tol)
y=a<=b+tol.*max(1,abs(b));y(isinf(a)&isinf(b)&a==b)=true;
end
function S=selectrank(T)
ids=unique(T.record_id,'sorted');ix=zeros(numel(ids),1);
for i=1:numel(ids),a=find(T.record_id==ids(i));[~,j]=sort(T.rank(a));a=a(j);pass=T.field_bound(a)<=.05&T.control_bound(a)<=.05&T.rank(a)<T.dimension(a);j=find(pass,1);if isempty(j),j=find(T.rank(a)==T.dimension(a),1);end;ix(i)=a(j);end
S=T(ix,:);
end
function V=matchrank(T,ids,ranks,m)
T=T(T.m==m,:);key=T.record_id+"|"+string(T.rank);[ok,i]=ismember(ids+"|"+string(ranks),key);assert(all(ok));V=T(i,:);
end
function r=grouppass(T)
[g,~]=findgroups(T.group_id);r=mean(splitapply(@all,T.certified,g));
end
function r=groupmean(x,id)
[g,~]=findgroups(id);r=mean(splitapply(@mean,x,g));
end
function h=hashfile(path)
md=java.security.MessageDigest.getInstance('SHA-256');f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));while ~feof(f),a=fread(f,1048576,'*uint8');md.update(a);end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
