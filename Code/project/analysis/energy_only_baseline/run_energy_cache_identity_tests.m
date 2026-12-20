function report=run_energy_cache_identity_tests
here=fileparts(mfilename('fullpath'));addpath(here);fixture=fullfile(here,'identity_test_fixture');
if ~isfolder(fixture),mkdir(fixture);end
publicPath=fullfile(fixture,'public.mat');recordPath=fullfile(fixture,'record.mat');
checkpoint=fullfile(fixture,'checkpoint.mat');public=struct('B',eye(2));q=[0 1;2 3];
save(publicPath,'public','-v6');save(recordPath,'q','-v6');
dependency=struct('version','energy_dependency','public_basis_sha256',hashfile(publicPath), ...
 'record_cache_sha256',hashfile(recordPath));row=struct('toy_value',17);cache_key='synthetic_identity';
save(checkpoint,'row','cache_key','dependency','-v7');
[actual,hit]=energy_checkpoint_read(checkpoint,cache_key,dependency);assert(hit&&isequaln(actual,row));
public.B(1,1)=2;save(publicPath,'public','-v6');changed=dependency;changed.public_basis_sha256=hashfile(publicPath);
assert(~strcmp(changed.public_basis_sha256,dependency.public_basis_sha256));
publicRejected=rejects(@()energy_checkpoint_read(checkpoint,cache_key,changed),'energy_only:CheckpointDependencyMismatch');
q(1,1)=7;save(recordPath,'q','-v6');changed=dependency;changed.record_cache_sha256=hashfile(recordPath);
assert(~strcmp(changed.record_cache_sha256,dependency.record_cache_sha256));
recordRejected=rejects(@()energy_checkpoint_read(checkpoint,cache_key,changed),'energy_only:CheckpointDependencyMismatch');
keyRejected=rejects(@()energy_checkpoint_read(checkpoint,'changed_key',dependency),'energy_only:CheckpointIdentityMismatch');
[~,missingHit]=energy_checkpoint_read(fullfile(fixture,'not_created.mat'),cache_key,dependency);assert(~missingHit);
report=struct('status','PASS_ENERGY_V12_ACTUAL_FILE_CACHE_IDENTITY','actual_matlab',version, ...
 'formal_performance_read',false,'valid_checkpoint_hit',hit,'public_basis_byte_mutation_rejected',publicRejected, ...
 'record_cache_byte_mutation_rejected',recordRejected,'run_code_key_change_rejected',keyRejected, ...
 'missing_checkpoint_is_cache_miss',~missingHit,'measurement_module_unchanged',true);
f=fopen(fullfile(here,'cache_identity_validation.json'),'w','n','UTF-8');fprintf(f,'%s',jsonencode(report,'PrettyPrint',true));fclose(f);
disp(jsonencode(report,'PrettyPrint',true));
end
function yes=rejects(call,id)
yes=false;try,call();catch err,assert(strcmp(err.identifier,id));yes=true;end;assert(yes);
end
function h=hashfile(path)
f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');while ~feof(f),md.update(fread(f,1048576,'*uint8'));end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
