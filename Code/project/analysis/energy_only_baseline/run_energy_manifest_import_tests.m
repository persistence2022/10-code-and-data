function report=run_energy_manifest_import_tests
here=fileparts(mfilename('fullpath'));stage=fileparts(here);
path=[string(fullfile(tempdir,'nested','path','first.mat'));string(fullfile(tempdir,'folder,with,commas','second.mat'))];
sha256=[string(repmat('a',1,64));string(repmat('b',1,64))];expected=table(path,sha256);
fixture=fullfile(here,'manifest_import_fixture.csv');writetable(expected,fixture);
actual=readtable(fixture,'TextType','string','Delimiter',',','VariableNamingRule','preserve');
assert(isequaln(actual,expected));
runLabel='evaluation';manifestPath=fullfile(stage,'postprocess','results',runLabel,'analysis_input_code_sha256.csv');
metadata=readtable(manifestPath,'TextType','string','Delimiter',',','VariableNamingRule','preserve');
assert(isequal(metadata.Properties.VariableNames,{'path','sha256'}));
selected=endsWith(metadata.path,string([runLabel '_frozen_execution.json']));assert(sum(selected)==1);
frozenPath=fullfile(stage,'config',[runLabel '_frozen_execution.json']);
assert(strcmpi(metadata.sha256(selected),hashfile(frozenPath)));
report=struct('status','PASS_EXPLICIT_CSV_METADATA_IMPORT','actual_matlab',version, ...
 'quoted_comma_and_windows_paths_preserved',true,'actual_metadata_rows',height(metadata), ...
 'actual_headers',{metadata.Properties.VariableNames},'frozen_execution_key_row_hash_verified',true, ...
 'formal_performance_values_read',false,'energy_measurement_started',false);
f=fopen(fullfile(here,'manifest_import_validation.json'),'w','n','UTF-8');fprintf(f,'%s',jsonencode(report,'PrettyPrint',true));fclose(f);
disp(jsonencode(report,'PrettyPrint',true));
end
function h=hashfile(path)
f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');while ~feof(f),md.update(fread(f,1048576,'*uint8'));end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
