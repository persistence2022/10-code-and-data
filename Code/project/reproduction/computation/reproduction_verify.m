function [result,cfg,prep,protocol]=reproduction_verify(here,project,out,deep)
freeze=jsondecode(fileread(fullfile(here,'dependency_integrity.json')));
assert(strcmp(reproduction_sha256(uint8([])),'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'));
assert(strcmp(freeze.local_manifest_sha256,reproduction_sha256(fullfile(here,'local_dependencies.csv'),'file')),'Reproduction:ManifestChanged','Frozen local manifest identity changed.');
assert(strcmp(freeze.protocol_sha256,reproduction_sha256(fullfile(here,'integration_protocol.json'),'file')),'Reproduction:ProtocolChanged','Preregistered smoke protocol identity changed.');
local=reproduction_rehash_table(fullfile(here,'local_dependencies.csv'),here,'relative_path');
required=reproduction_rehash_table(fullfile(here,'required_dependencies.csv'),project,'project_relative_path');
archive=struct('executed',false,'reason','smoke verifies required current dependencies; complete archived files are checked by verify');
if deep,archive=reproduction_rehash_table(fullfile(here,'archive_dependencies.csv'),project,'project_relative_path');archive.executed=true;end
s2=fullfile(project,'analysis');s3=fullfile(project,'extensions');
cfg=jsondecode(fileread(fullfile(here,'config','formal_config.json')));
protocol=jsondecode(fileread(fullfile(here,'integration_protocol.json')));
assert(isequal(cfg.exponents(:)',[3 5])&&cfg.primary_exponent==3&&cfg.nearcritical_tau==.05);
assert(cfg.field_tolerance==.05&&cfg.control_tolerance==.05&&cfg.anchors==16&&cfg.stress_chunk_locations==128);
assert(cfg.numerical_budget&&~cfg.formal_directed_rounding_certificate&&cfg.folds==17&&cfg.bootstrap_replicates==2000);
assert(cfg.verification_violation_tolerance_relative_peak==1e-8);
prep=load(fullfile(s2,'cache','prepared_inputs.mat'));
M=fatigue.read_manifest(fullfile(project,'recovery','reconstruction_manifest.csv'));
assert(isequal(M.run_id,prep.M.run_id));prep.M=M;
prep.F=fatigue.read_manifest(fullfile(project,'partition','planned_validation_folds.csv'));
assert(height(prep.M)==342&&numel(unique(prep.M.run_id))==342);
assert(isequal(size(prep.H),[5376 6])&&isequal(size(prep.C),[6 6 342])&&isequal(size(prep.Cmulti),[54 54 342]));
singlePa=readmatrix(fullfile(project,'recovery','candidate_nominal_H_1p0m.csv'));
assert(isequal(singlePa/1e6,prep.H),'Reproduction:StressUnits','Pa-to-MPa conversion mismatch.');
multi=load(fullfile(s2,'mechanics','multistation_operator_midpoint.mat'),'H');
assert(isequal(size(multi.H),[5376 54])&&all(isfinite(multi.H),'all'));
assert(strcmp(prep.source.source_units,'s,N,Nm')&&strcmp(prep.source.stress_units,'MPa'));
assert(isequal(string(prep.source.channel_order(:))',["Fx","Fy","Fz","Mx","My","Mz"]));
F=prep.F;folds=unique(F.fold_id);assert(numel(folds)==17&&height(F)==342*17);
assert(sum(F.role=="diagnostic")==6*17);
F=F(F.role~="diagnostic",:);
groupChecks=0;blockChecks=0;
for fold=folds'
 t=F(F.fold_id==fold,:);assert(height(t)==336&&numel(unique(t.run_id))==336);
 for group=unique(t.group_id)'
  assert(numel(unique(t.role(t.group_id==group)))==1,'Reproduction:GroupLeakage','An associated group crosses data roles.');groupChecks=groupChecks+1;
 end
 for block=unique(t.block_id)'
  assert(numel(unique(t.role(t.block_id==block)))==1,'Reproduction:BlockLeakage','A complete validation block crosses data roles.');blockChecks=blockChecks+1;
 end
end
tests=F(F.role=="test_internal",:);assert(height(tests)==336&&numel(unique(tests.run_id))==336&&numel(unique(tests.group_id))==102);
assert(license('test','Signal_Toolbox')==1&&~isempty(which('rainflow')),'Reproduction:RainflowDependency','Signal Processing Toolbox rainflow is required.');
assert(maxNumCompThreads==1,'Reproduction:Threads','Invoke with -singleCompThread for this registered deterministic smoke.');
env=struct('matlab',version,'release',version('-release'),'computer',computer,'computational_threads',maxNumCompThreads, ...
 'rainflow_path',which('rainflow'),'signal_toolbox_license_test',license('test','Signal_Toolbox'),'toolboxes',ver, ...
 'parallel_pool_used',false,'compatibility_target','R2024b','actual_execution_language','MATLAB');
fatigue.writejson(fullfile(out,'environment.json'),env);
result=struct('status','PASS_IDENTITY_PARAMETER_UNIT_SPLIT_VERIFICATION','local',local,'required',required,'archive',archive, ...
 'parameters_checked',true,'Pa_to_MPa_exact',true,'record_count',342,'formal_records',336,'formal_groups',102,'blocks',17, ...
 'group_role_checks',groupChecks,'block_role_checks',blockChecks,'each_formal_record_tested_once',true, ...
 'main_stress_recovery','Declared linear nominal recovery from manufacturer integrated dynamic section resultants; coordinate alignment retained from confirmed configuration.');
fatigue.writejson(fullfile(out,'identity_parameter_unit_split_verification.json'),result);
end
