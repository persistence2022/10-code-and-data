function report=test_source_reuse(analysis)
here=fileparts(mfilename('fullpath'));
if nargin<1,analysis=fullfile(fileparts(fileparts(here)),'analysis');end
addpath(here,analysis,fullfile(analysis,'certificate','src'));
outdir=fullfile(here,'executed');if ~isfolder(outdir),mkdir(outdir);end
diary(fullfile(outdir,'matlab_execution.log'));cleanup=onCleanup(@()diary('off'));
assert(maxNumCompThreads==1,'Start MATLAB with -singleCompThread for paired timings.');
cfg=jsondecode(fileread(fullfile(analysis,'config','analysis_config.json')));
ids={'DLC12d0v12s1','DLC24Ad0v14s1','DLC64d0v22s1'};
folds={'1.2_v12','2.4_v14','6.4_v22'};models={'single6','multilevel54'};
label='evaluation';inputs={fullfile(analysis,'config','analysis_config.json'), ...
 fullfile(analysis,'cache','prepared_inputs.mat'),fullfile(analysis,'mechanics','multistation_operator_midpoint.mat')};
for i=1:3
 inputs{end+1}=fullfile(analysis,'cache','records',[ids{i} '.mat']);
 for j=1:2,inputs{end+1}=fullfile(analysis,'results',label,models{j},folds{i},'training_fit.mat');end
end
code=[dir(fullfile(here,'*.m'));dir(fullfile(analysis,'certificate','src','*.m')); ...
 dir(fullfile(analysis,'+fatigue','sha256.m'))];
manifest=cell(0,1);
for i=1:numel(inputs),manifest{end+1}=struct('role','input','path',inputs{i},'sha256',fatigue.sha256(inputs{i},'file'));end
for i=1:numel(code)
 path=fullfile(code(i).folder,code(i).name);manifest{end+1}=struct('role','code','path',path,'sha256',fatigue.sha256(path,'file'));
end
identity=struct('records',{ids},'repeats',3, ...
 'protocol','warm each implementation, alternate old/new order, one MATLAB computational thread, all fixed ranks', ...
 'manifest',[manifest{:}]);
identity.execution_key=fatigue.sha256(unicode2native(jsonencode(identity),'UTF-8'));
fatigue.writejson(fullfile(outdir,'execution_identity_before_run.json'),identity);
base=load(fullfile(analysis,'cache','prepared_inputs.mat'),'H');
hm=load(fullfile(analysis,'mechanics','multistation_operator_midpoint.mat'),'H');
rng(20261018,'twister');fixtures={ones(1,4),ones(8,4),[zeros(1,4);1 2 -3 4], ...
 [0 1 2 -1;1 1 0 -1;1 1 0 -1;0 -1 2 1;-1 0 -1 1;0 1 2 -1],randn(129,4)};
fixtureChecks=0;
for f=1:numel(fixtures)
 for joint=[false true]
  q=fixtures{f};B=diag([1 2 3 4]);o=struct('T',1,'m',[3 5],'joint',joint);
  ss=cert_prepare_source_exact(q,B,o,1:4);
  for k=1:4,assert(isequaln(cert_encode(q,B,k,o),cert_encode_reuse_exact(ss,k)));fixtureChecks=fixtureChecks+1;end
 end
end
q=randn(7,4);B=zeros(4);o=struct('T',1,'m',[3 5],'joint',true);
ss=cert_prepare_source_exact(q,B,o,4);assert(isequaln(cert_encode(q,B,4,o),cert_encode_reuse_exact(ss,4)));fixtureChecks=fixtureChecks+1;
rows=cell(0,1);packetChecks=0;decoderChecks=0;started=tic;
for i=1:3
 record=load(fullfile(analysis,'cache','records',[ids{i} '.mat']));
 for j=1:2
  model=models{j};F=load(fullfile(analysis,'results',label,model,folds{i},'training_fit.mat'),'fit');
  if j==1,q=record.q-record.mu;H=base.H;ranks=cfg.single6_ranks(:)';
  else,q=record.q_multi-record.mu_multi;H=hm.H/1e6;ranks=cfg.multilevel54_ranks(:)';end
  o=struct('T',record.T,'m',[3 5],'joint',true);
  for b=1:2
   B=F.fit.methods{b}.B;method=char(F.fit.methods{b}.name);
   fprintf('CHECK %s %s %s N=%d ranks=%d\n',ids{i},model,method,size(q,1),numel(ranks));
   old=all_old(q,B,ranks,o);[new,prep]=all_new(q,B,ranks,o);
   for z=1:numel(ranks),assert(isequaln(old{z},new{z}),'Packet mismatch');end
   packetChecks=packetChecks+numel(ranks);
   for z=1:numel(ranks)
    packet=old{z};save(fullfile(outdir,'old_packet_scratch.mat'),'packet','-v6');
    packet=new{z};save(fullfile(outdir,'new_packet_scratch.mat'),'packet','-v6');
    a=dir(fullfile(outdir,'old_packet_scratch.mat'));c=dir(fullfile(outdir,'new_packet_scratch.mat'));assert(a.bytes==c.bytes);
   end
   public=struct('H',H,'B',B,'G',F.fit.methods{b}.G);
   opts=struct('chunk_size',cfg.stress_chunk_locations,'numerical_budget',true, ...
    'tau',cfg.nearcritical_tau,'field_tolerance',cfg.field_tolerance,'control_tolerance',cfg.control_tolerance);
   z=min(5,numel(ranks));a=cert_decode(old{z},public,opts);c=cert_decode(new{z},public,opts);
   timingFields={'prediction_seconds','decode_seconds','common_numerical_seconds','axis_decision_seconds','joint_decision_seconds'};
   assert(isequaln(rmfield(a,timingFields),rmfield(c,timingFields)));decoderChecks=decoderChecks+1;
   oldTime=zeros(3,1);newTime=oldTime;
   for rep=1:3
    if mod(rep,2)
     t=tic;old=all_old(q,B,ranks,o);oldTime(rep)=toc(t);
     t=tic;new=all_new(q,B,ranks,o);newTime(rep)=toc(t);
    else
     t=tic;new=all_new(q,B,ranks,o);newTime(rep)=toc(t);
     t=tic;old=all_old(q,B,ranks,o);oldTime(rep)=toc(t);
    end
    for z=1:numel(ranks),assert(isequaln(old{z},new{z}));end
    packetChecks=packetChecks+numel(ranks);
    rows{end+1}=struct('record_id',ids{i},'model',model,'method',method, ...
     'samples',size(q,1),'duration_s',record.T,'rank_count',numel(ranks),'repeat',rep, ...
     'old_seconds',oldTime(rep),'reuse_seconds',newTime(rep),'speedup',oldTime(rep)/newTime(rep), ...
     'packet_fields_exact',true,'max_absolute_numeric_difference',0,'unique_joint_pairs',prep.unique_joint_pairs);
   end
   fprintf('PASS median old %.5fs reuse %.5fs speedup %.3fx\n',median(oldTime),median(newTime),median(oldTime)/median(newTime));
   writetable(struct2table([rows{:}]),fullfile(outdir,'paired_source_benchmark.csv'));
  end
 end
end
delete(fullfile(outdir,'old_packet_scratch.mat'));delete(fullfile(outdir,'new_packet_scratch.mat'));
for i=1:numel(identity.manifest)
 assert(strcmp(fatigue.sha256(identity.manifest(i).path,'file'),identity.manifest(i).sha256));
end
report=struct('status','PASS_EXACT_SOURCE_PACKET_AND_RECEIVER_EQUIVALENCE', ...
 'matlab',version,'computational_threads',maxNumCompThreads, ...
 'execution_key',identity.execution_key,'elapsed_seconds',toc(started), ...
 'real_records',3,'families',3,'models',2,'basis_methods',2,'real_case_combinations',12, ...
 'fixture_packet_checks',fixtureChecks,'real_packet_checks',packetChecks,'receiver_comparisons',decoderChecks, ...
 'paired_timing_rows',numel(rows),'max_absolute_numeric_difference',0,'timing_run_class','single_thread_isolated_benchmark', ...
 'all_input_and_code_sha256_unchanged',true, ...
 'scope','source encoder full-rank search with preparation included, matched packets, exponents and all fixed ranks');
fatigue.writejson(fullfile(outdir,'benchmark_summary.json'),report);disp(report);
end
function out=all_old(q,B,ranks,o)
out=cell(size(ranks));for z=1:numel(ranks),out{z}=cert_encode(q,B,ranks(z),o);end
end
function [out,timing]=all_new(q,B,ranks,o)
[s,timing]=cert_prepare_source_exact(q,B,o,ranks);out=cell(size(ranks));
for z=1:numel(ranks),out{z}=cert_encode_reuse_exact(s,ranks(z));end
end
