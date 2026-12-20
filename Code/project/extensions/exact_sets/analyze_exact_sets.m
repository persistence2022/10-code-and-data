function report=analyze_exact_sets
here=fileparts(mfilename('fullpath'));stage=fileparts(here);base=fullfile(fileparts(stage),'analysis');
out=fullfile(here,'results');if ~isfolder(out),mkdir(out);end
addpath(here,fullfile(base,'certificate','src'));
timer=tic;tau=.05;run='evaluation';
intervals=[0 0;0 1;0 2;1 1;1 2;2 2];enumRows={};
for P=1:4
 for code=0:6^P-1
  choice=mod(floor(code./(6.^(0:P-1))),6)+1;lo=intervals(choice,1);hi=intervals(choice,2);
  bits=dec2bin(0:2^P-1,P)-'0';vertices=lo'+bits.*(hi-lo)';
  for tolerance=[0 .05 .5 .9]
   [inn,outer]=exact_exact_nearcritical_sets(lo,hi,tolerance);
   membership=vertices>=(1-tolerance)*max(vertices,[],2);
   assert(isequal(inn,all(membership,1)')&&isequal(outer,any(membership,1)'));
   old=lo>=(1-tolerance)*max(hi);
   assert(all(~old|inn));
   enumRows{end+1}=struct('positions',P,'interval_code',code,'tau',tolerance,'corners',2^P,'old_inner',sum(old),'exact_inner',sum(inn),'exact_outer',sum(outer),'universal_matches',true,'existential_matches',true);
  end
 end
end
enumeration=struct2table(vertcat(enumRows{:}));assert(height(enumeration)==6216);
writetable(enumeration,fullfile(out,'exhaustive_box_enumeration.csv'));
files=dir(fullfile(base,'cache','cases',run,'*','*','test','*.mat'));assert(numel(files)==672);
methods=["PCA","response_POD"];summaries=["axis","joint8","axis_anchor16","joint8_anchor16"];
rows={};sources={};sourceKeys=strings(0,1);
for fi=1:numel(files)
 path=fullfile(files(fi).folder,files(fi).name);a=load(path,'result');a=a.result;
 bits=split(string(files(fi).folder),filesep);model=bits(end-2);fold=bits(end-1);
 truthPath=fullfile(base,'cache','truth',model,string(a.record_id)+".mat");z=load(truthPath,'full');
 assert(string(z.full.source_sha256)==string(a.source_sha256));J=z.full.J;
 target=fullfile(out,'case_sets',model,fold);if ~isfolder(target),mkdir(target);end
 update=struct('version','exact_interval_sets','source_case_path',string(path),'source_case_sha256',hashfile(path), ...
  'source_truth_sha256',hashfile(truthPath),'record_id',string(a.record_id),'model',model,'tau',tau,'sets',{cell(2,4)});
 sources{end+1}=struct('path',string(path),'sha256',string(update.source_case_sha256));
 if ~ismember(string(truthPath),sourceKeys)
  sources{end+1}=struct('path',string(truthPath),'sha256',string(update.source_truth_sha256));sourceKeys(end+1)=truthPath;
 end
 for b=1:2
  for s=1:4
   x=a.selected_fields{b,s};old=cert_box_decisions_general(x.predJ,x.lower,x.upper,struct('tau',tau));
   assert(isequal(old.inner,x.inner)&&isequal(old.outer,x.outer));
   revised=cert_box_decisions_exact(x.predJ,x.lower,x.upper,struct('tau',tau));
   assert(isequaln(rmfield(old,'inner'),rmfield(revised,'inner')));
   truth=J>=(1-tau)*max(J,[],1);
   assert(all(~revised.inner|truth,'all')&&all(~truth|revised.outer,'all'));
   update.sets{b,s}=struct('method',methods(b),'summary',summaries(s),'rank',x.rank,'inner',revised.inner,'outer',revised.outer);
   for mIndex=1:2
    rows{end+1}=struct('record_id',string(a.record_id),'model',model,'fold_id',fold,'method',methods(b), ...
     'summary',summaries(s),'rank',x.rank,'m',2*mIndex+1,'points',size(J,1),'old_inner_count',sum(old.inner(:,mIndex)), ...
     'exact_inner_count',sum(revised.inner(:,mIndex)),'added_inner_points',sum(revised.inner(:,mIndex)&~old.inner(:,mIndex)), ...
     'outer_count',sum(revised.outer(:,mIndex)),'true_nearcritical_count',sum(truth(:,mIndex)), ...
     'inner_false_positives',sum(revised.inner(:,mIndex)&~truth(:,mIndex)), ...
     'outer_false_negatives',sum(truth(:,mIndex)&~revised.outer(:,mIndex)), ...
     'selected_point',old.selected_index(mIndex),'selected_inside_old_inner',old.inner(old.selected_index(mIndex),mIndex), ...
     'selected_inside_exact_inner',revised.inner(old.selected_index(mIndex),mIndex),'scalar_decisions_identical',true);
   end
  end
 end
 save(fullfile(target,string(a.record_id)+".mat"),'update','-v7');
end
R=struct2table(vertcat(rows{:}));writetable(R,fullfile(out,'selected_exact_sets.csv'));
keys=unique(R(:,{'model','method','summary','m'}),'rows');agg={};
for i=1:height(keys)
 v=R(R.model==keys.model(i)&R.method==keys.method(i)&R.summary==keys.summary(i)&R.m==keys.m(i),:);
 r=table2struct(keys(i,:));r.records=height(v);r.records_with_larger_inner=sum(v.added_inner_points>0);r.total_added_points=sum(v.added_inner_points);
 r.maximum_added_points=max(v.added_inner_points);r.selected_membership_gains=sum(~v.selected_inside_old_inner&v.selected_inside_exact_inner);
 r.inner_false_positives=sum(v.inner_false_positives);r.outer_false_negatives=sum(v.outer_false_negatives);agg{end+1}=r;
end
writetable(struct2table(vertcat(agg{:})),fullfile(out,'exact_set_summary.csv'));
figRoot=fullfile(base,'figures_formal','results',run);
P=readtable(fullfile(figRoot,'F08_spatial_certificates_data_points.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
M=readtable(fullfile(figRoot,'F08_spatial_certificates_data_members.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
P.old_inner=P.inner;
for id=unique(P.record_id)'
 ix=P.record_id==id;[inn,outer]=exact_exact_nearcritical_sets(P.lower(ix),P.upper(ix),tau);
 assert(all(outer==logical(P.outer(ix))));P.inner(ix)=double(inn);
 for member=unique(P.Member(ix))'
  mm=M.record_id==id&M.Member==member;pp=ix&P.Member==member;assert(sum(mm)==1);M.contains_inner(mm)=double(any(P.inner(pp)));
 end
end
writetable(P,fullfile(out,'F08_spatial_certificates_data_points.csv'));writetable(M,fullfile(out,'F08_spatial_certificates_data_members.csv'));
for f=["exact_exact_nearcritical_sets.m","cert_box_decisions_exact.m","analyze_exact_sets.m","exact_exact_nearcritical_sets.m"]
 path=fullfile(here,f);sources{end+1}=struct('path',string(path),'sha256',string(hashfile(path)));
end
path=fullfile(base,'certificate','src','cert_box_decisions_general.m');sources{end+1}=struct('path',string(path),'sha256',string(hashfile(path)));
writetable(struct2table(vertcat(sources{:})),fullfile(out,'input_code_sha256.csv'));
report=struct('status','PASS_EXACT_BOX_SET_REFINEMENT','actual_matlab',version,'completed_utc',char(datetime('now','TimeZone','UTC')), ...
 'elapsed_seconds',toc(timer),'exhaustive_cases',height(enumeration),'formal_case_files',672,'selected_fields',672*8, ...
 'selected_field_exponent_rows',height(R),'point_exponent_checks',sum(R.points),'rows_with_inner_gain',sum(R.added_inner_points>0), ...
 'total_added_points',sum(R.added_inner_points),'scalar_decisions_changed',0,'rank_changes',0,'point_prediction_changes',0, ...
 'inner_false_positives',sum(R.inner_false_positives),'outer_false_negatives',sum(R.outer_false_negatives), ...
 'all_rank_rainflow_reexecuted',false,'scope','New exact set query on every completed formal selected interval; frozen interval construction and scalar decisions reused with SHA identity.');
fid=fopen(fullfile(out,'execution_summary.json'),'w');fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));fclose(fid);disp(report);
end
function result=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),v=fread(fid,8*1024*1024,'*uint8');md.update(v);end
result=lower(reshape(dec2hex(typecast(md.digest(),'uint8'))',1,[]));
end
