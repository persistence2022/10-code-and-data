function report=verify_entry_guards(completedOutput,guardOutput)
here=fileparts(mfilename('fullpath'));project=fileparts(fileparts(here));
project=char(java.io.File(project).getCanonicalPath());
completedOutput=char(java.io.File(char(completedOutput)).getCanonicalPath());
out=char(java.io.File(char(guardOutput)).getCanonicalPath());
assert(isfolder(completedOutput),'Reproduction:CompletedOutput','Provide an existing completed output directory.');
for candidate={completedOutput,out}
 value=candidate{1};
 assert(~strcmpi(value,project)&&~startsWith(lower(value),[lower(project) filesep]), ...
  'Reproduction:Output','Test outputs must be outside the supplied project.');
end
assert(~isfolder(out)&&~isfile(out),'Reproduction:ExistingOutput','Choose a new guard output directory.');
oldPath=path;pathCleanup=onCleanup(@()path(oldPath));
addpath(here,fullfile(project,'code'),'-begin');
expectedEntry=char(java.io.File(fullfile(project,'code','run_reproduction.m')).getCanonicalPath());
assert(strcmpi(char(java.io.File(which('run_reproduction')).getCanonicalPath()),expectedEntry), ...
 'Reproduction:Resolution','Unexpected public reproduction entry.');
mkdir(out);diary(fullfile(out,'matlab_guards.log'));cl=onCleanup(@()diary('off'));
rows={};rows{end+1}=expect(@()run_reproduction('smoke',completedOutput,project),'Reproduction:ExistingOutput','existing_output_rejected');
projectOutput=fullfile(project,'guard_output_rejection_fixture');
rows{end+1}=expect(@()run_reproduction('smoke',projectOutput,project),'Reproduction:Output','project_local_output_rejected');
unknownOutput=fullfile(out,'unknown_action_output');
rows{end+1}=expect(@()run_reproduction('unknown_action',unknownOutput,project),'Reproduction:Action','unknown_action_rejected');
assert(~isfolder(unknownOutput)&&~isfile(unknownOutput),'Reproduction:UnexpectedOutput','Rejected action created output.');
p=fullfile(out,'changed_input_fixture.bin');fid=fopen(p,'wb');fwrite(fid,uint8([1 2 3]),'uint8');fclose(fid);
T=table("changed_input_fixture.bin",string(reproduction_sha256(p,'file')),'VariableNames',{'relative_path','sha256'});
manifest=fullfile(out,'changed_input_fixture_manifest.csv');writetable(T,manifest);
reproduction_rehash_table(manifest,out,'relative_path');fid=fopen(p,'ab');fwrite(fid,uint8(4),'uint8');fclose(fid);
rows{end+1}=expect(@()reproduction_rehash_table(manifest,out,'relative_path'),'Reproduction:ChangedDependency','changed_source_sha_rejected');
T.relative_path="../outside";writetable(T,fullfile(out,'path_fixture_manifest.csv'));
rows{end+1}=expect(@()reproduction_rehash_table(fullfile(out,'path_fixture_manifest.csv'),out,'relative_path'),'Reproduction:UnsafeRelativePath','dependency_traversal_rejected');
empty=fullfile(out,'empty_fixture.bin');fid=fopen(empty,'wb');fclose(fid);
assert(strcmp(reproduction_sha256(empty,'file'),'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'));
rows{end+1}=struct('test',"empty_file_standard_digest",'identifier',"SHA256_empty_standard",'passed',true);
R=struct2table([rows{:}]);writetable(R,fullfile(out,'guard_checks.csv'));
report=struct('status','PASS_REPRODUCTION_ENTRY_GUARDS','checks',height(R),'all_pass',all(R.passed), ...
 'actual_matlab',version,'completed_output',completedOutput,'code_sha256',reproduction_sha256([mfilename('fullpath') '.m'],'file'), ...
 'fixture_scope','Changed fixture bytes with the original expected digest test SHA-256 rejection. All fixture files are confined to the external guard output directory.');
fid=fopen(fullfile(out,'entry_guard_results.json'),'w','n','UTF-8');
assert(fid>=0,'Reproduction:ReportOutput','Cannot open guard result output.');
fileCleanup=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));disp(report);
end
function row=expect(callback,identifier,name)
caught=false;try,callback();catch problem,caught=strcmp(problem.identifier,identifier);if ~caught,rethrow(problem);end,end
assert(caught,'Reproduction:GuardDidNotReject','Expected %s',identifier);
row=struct('test',string(name),'identifier',string(identifier),'passed',true);
end
