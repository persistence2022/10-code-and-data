function result=compute_reproduction(action,out)
here=fileparts(mfilename('fullpath'));project=fileparts(fileparts(here));
action=char(action);assert(ismember(action,{'verify','smoke'}),'Reproduction:Action','Action must be verify or smoke.');
out=char(java.io.File(char(out)).getCanonicalPath());
assert(~isfolder(out)&&~isfile(out),'Reproduction:ExistingOutput','Choose a new output directory.');
assert(~startsWith(lower(out),[lower(project) filesep]),'Reproduction:Output','Outputs must be outside the supplied project.');
snapshot=fullfile(here,'snapshot');
addpath(here,snapshot,fullfile(snapshot,'certificate'),fullfile(snapshot,'source_reuse'),fullfile(snapshot,'exact_sets'));
for name={'cert_encode','cert_decode','cert_apply_anchors','cert_prepare_source_exact','cert_box_decisions_exact','fatigue.score'}
 assert(startsWith(which(name{1}),snapshot),'Reproduction:Resolution','Unexpected function: %s',name{1});
end
mkdir(out);diary(fullfile(out,'matlab_execution.log'));cleanup=onCleanup(@()diary('off'));
began=tic;
try
 [verified,cfg,prep,protocol]=reproduction_verify(here,project,out,strcmp(action,'verify'));
 if strcmp(action,'verify'),result=verified;else,result=reproduction_smoke(here,project,out,cfg,prep,protocol);end
 result.actual_matlab=version;result.elapsed_seconds=toc(began);
 reproduction_rehash_table(fullfile(here,'local_dependencies.csv'),here,'relative_path');
 reproduction_rehash_table(fullfile(here,'required_dependencies.csv'),project,'project_relative_path');
 result.dependencies_unchanged=true;
 fatigue.writejson(fullfile(out,'execution_summary.json'),result);
 disp(jsonencode(result,PrettyPrint=true));
catch e
 fatigue.writejson(fullfile(out,'failure.json'),struct('identifier',e.identifier,'message',e.message,'stack',e.stack));
 rethrow(e);
end
end
