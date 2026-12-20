function identity=execution_identity(p,cfg,prepared,runmode)
core=dir(fullfile(p.root,'+fatigue','*.m'));
cert=dir(fullfile(p.root,'certificate','src','*.m'));
listing=[core;cert;dir(fullfile(p.root,'run_pipeline.m'))];rows=cell(numel(listing),1);
for i=1:numel(listing)
    f=fullfile(listing(i).folder,listing(i).name);
    rows{i}=struct('path',erase(string(f),string(p.root)+filesep),'sha256',string(fatigue.sha256(f,'file')));
end
codeTable=struct2table([rows{:}]);codeTable=sortrows(codeTable,'path');
configSHA=fatigue.sha256(fullfile(p.config,'analysis_config.json'),'file');
inputFiles={fullfile(p.cache,'prepared_inputs.mat'),fullfile(p.root,'mechanics','multistation_operator_midpoint.mat'), ...
    fullfile(p.recovery,'candidate_nominal_H_1p0m.csv'),fullfile(p.recovery,'reconstruction_manifest.csv'), ...
    fullfile(p.partition,'planned_validation_folds.csv')};
inputs=cell(numel(inputFiles),1);
for j=1:numel(inputFiles)
    inputs{j}=struct('path',inputFiles{j},'sha256',fatigue.sha256(inputFiles{j},'file'));
end
payload=jsonencode(struct('code',table2struct(codeTable),'config_sha256',configSHA,'source',prepared.source,'inputs',[inputs{:}]));
key=fatigue.sha256(unicode2native(payload,'UTF-8'));
identity=struct('cache_key',key,'code',table2struct(codeTable),'config_sha256',configSHA, ...
    'configuration',cfg,'source',prepared.source,'inputs',[inputs{:}],'created_at',char(datetime('now','TimeZone','Asia/Shanghai')), ...
    'run_label',[char(runmode) '_' key(1:12)],'scope','scientific code and configuration identity before execution');
fatigue.writejson(fullfile(p.config,[identity.run_label '_frozen_execution.json']),identity);
writetable(codeTable,fullfile(p.config,[identity.run_label '_code_manifest.csv']));
snapshot=fullfile(p.root,'versions',key(1:12));
for j=1:height(codeTable)
    original=fullfile(p.root,codeTable.path(j));destination=fullfile(snapshot,codeTable.path(j));
    if ~isfolder(fileparts(destination)),mkdir(fileparts(destination));end
    if ~isfile(destination),copyfile(original,destination);end
    assert(strcmp(fatigue.sha256(destination,'file'),codeTable.sha256(j)));
end
frozenConfig=fullfile(snapshot,'analysis_config.json');
if ~isfile(frozenConfig),copyfile(fullfile(p.config,'analysis_config.json'),frozenConfig);end
assert(strcmp(fatigue.sha256(frozenConfig,'file'),configSHA));
end
