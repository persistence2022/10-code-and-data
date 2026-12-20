function review=verify_source_entry_exact
here=fileparts(mfilename('fullpath'));analysis=fullfile(fileparts(fileparts(here)),'analysis');
addpath(here,analysis,fullfile(analysis,'certificate','src'));
out=fullfile(here,'source_entry_execution');assert(~isfolder(out),'Keep prior execution and select a fresh directory.');mkdir(out);
r=struct('record_file',fullfile(analysis,'cache','records','DLC24Ad0v14s1.mat'), ...
 'fit_file',fullfile(analysis,'results','evaluation','multilevel54','2.4_v14','training_fit.mat'), ...
 'config_file',fullfile(analysis,'config','analysis_config.json'),'model','multilevel54','basis_index',2, ...
 'output_folder',fullfile(out,'fresh_packets'));
for n={'record','fit','config'},r.([n{1} '_sha256'])=fatigue.sha256(r.([n{1} '_file']),'file');end
path=fullfile(out,'source_request.json');fatigue.writejson(path,r);
result=encode_source_request_exact(path);record=load(r.record_file);f=load(r.fit_file,'fit');
q=record.q_multi-record.mu_multi;B=f.fit.methods{2}.B;o=struct('T',record.T,'m',[3 5],'joint',true);
for i=1:numel(result.files)
 a=load(result.files(i).file,'packet');b=cert_encode(q,B,result.files(i).rank,o);
 assert(isequaln(a.packet,b));assert(strcmp(fatigue.sha256(result.files(i).file,'file'),result.files(i).sha256));
end
existingRejected=false;try,encode_source_request_exact(path);catch e,existingRejected=strcmp(e.identifier,'Extension:ExistingOutput');end
r.record_sha256=repmat('0',1,64);r.output_folder=fullfile(out,'must_not_be_created');
bad=fullfile(out,'changed_source_request.json');fatigue.writejson(bad,r);
staleRejected=false;try,encode_source_request_exact(bad);catch e,staleRejected=strcmp(e.identifier,'Extension:InputChanged');end
assert(existingRejected&&staleRejected&&~isfolder(r.output_folder));
review=struct('status','PASS_ACTUAL_SOURCE_ENTRY_AND_IDENTITY_REJECTION', ...
 'actual_matlab',version,'new_packets',numel(result.files),'all_fields_exactly_equal_to_frozen_encoder',true, ...
 'stale_input_rejected_before_compute',staleRejected,'existing_output_rejected_without_overwrite',existingRejected, ...
 'source_execution_key',result.execution_key,'fresh_execution_summary',fullfile(out,'fresh_packets','execution_summary.json'), ...
 'entry_sha256',fatigue.sha256(fullfile(here,'encode_source_request_exact.m'),'file'), ...
 'test_sha256',fatigue.sha256(mfilename('fullpath')+".m",'file'));
fatigue.writejson(fullfile(out,'verification.json'),review);disp(review);
end
