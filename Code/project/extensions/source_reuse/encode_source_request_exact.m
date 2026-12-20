function result=encode_source_request_exact(requestPath)
here=fileparts(mfilename('fullpath'));r=jsondecode(fileread(requestPath));
analysis=fileparts(fileparts(r.config_file));addpath(here,analysis,fullfile(analysis,'certificate','src'));
for name={'record','fit','config'}
 p=r.([name{1} '_file']);expected=r.([name{1} '_sha256']);
 assert(isfile(p)&&strcmpi(fatigue.sha256(p,'file'),expected),'Extension:InputChanged','Input identity mismatch: %s',p);
end
assert(~isfolder(r.output_folder),'Extension:ExistingOutput','Use a new output folder for each actual execution.');
cfg=jsondecode(fileread(r.config_file));record=load(r.record_file);f=load(r.fit_file,'fit');
assert(ismember(r.model,{'single6','multilevel54'})&&ismember(r.basis_index,[1 2]));
if strcmp(r.model,'single6'),q=record.q-record.mu;ranks=cfg.single6_ranks(:)';
else,q=record.q_multi-record.mu_multi;ranks=cfg.multilevel54_ranks(:)';end
B=f.fit.methods{r.basis_index}.B;o=struct('T',record.T,'m',cfg.exponents(:)','joint',true);
code=[dir(fullfile(here,'cert_encode_reuse_exact.m'));dir(fullfile(here,'cert_prepare_source_exact.m'));dir(fullfile(here,'encode_source_request_exact.m')); ...
 dir(fullfile(analysis,'certificate','src','cert_rf_root.m'));dir(fullfile(analysis,'certificate','src','cert_gamma.m')); ...
 dir(fullfile(analysis,'certificate','src','cert_linf_root_bound.m'))];
c=cell(numel(code),1);
for i=1:numel(code),p=fullfile(code(i).folder,code(i).name);c{i}=struct('path',p,'sha256',fatigue.sha256(p,'file'));end
identity=struct('request_sha256',fatigue.sha256(requestPath,'file'),'request',r,'code',[c{:}], ...
 'ranks',ranks,'actual_matlab',version,'input_verified_before_compute',true);
identity.execution_key=fatigue.sha256(unicode2native(jsonencode(identity),'UTF-8'));
mkdir(r.output_folder);fatigue.writejson(fullfile(r.output_folder,'identity_before_run.json'),identity);
t=tic;[s,preparation]=cert_prepare_source_exact(q,B,o,ranks);files=cell(numel(ranks),1);
for i=1:numel(ranks)
 packet=cert_encode_reuse_exact(s,ranks(i));path=fullfile(r.output_folder,sprintf('packet_rank_%02d.mat',ranks(i)));
 save(path,'packet','-v6');finfo=dir(path);
 files{i}=struct('rank',ranks(i),'file',path,'bytes',finfo.bytes,'sha256',fatigue.sha256(path,'file'));
end
result=struct('status','EXECUTED_FRESH_SOURCE_PACKET_SERIES','execution_key',identity.execution_key, ...
 'record_id',record.record_id,'model',r.model,'basis_index',r.basis_index, ...
 'elapsed_seconds',toc(t),'preparation',preparation,'files',[files{:}], ...
 'wire_interface','original certificate packet fields; provenance manifest is local and not added to the packet');
fatigue.writejson(fullfile(r.output_folder,'execution_summary.json'),result);
end
