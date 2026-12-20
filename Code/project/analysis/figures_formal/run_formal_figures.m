function report=run_formal_figures(runLabel)
here=fileparts(mfilename('fullpath'));addpath(here);stage=fileparts(here);
if nargin==0
 p=fullfile(stage,'results','latest_formal_run.json');
 assert(isfile(p),'FF:FormalNotComplete','No completed formal run is registered.');
 q=jsondecode(fileread(p));runLabel=string(q.run_label);
end
runLabel=string(runLabel);
assert((runLabel=="evaluation"||startsWith(runLabel,"formal_"))&&~contains(lower(runLabel),["smoke","synthetic","layout"]),'FF:RunScope','A real completed formal run is required.');
D=ff_load(stage,runLabel);
out=fullfile(here,'results',runLabel);if ~isfolder(out),mkdir(out);end
diary(fullfile(out,'figure_run.log'));guard=onCleanup(@()diary('off'));
fprintf('quantitative_figures | %s | %s\n',version,runLabel);tic;
items=ff_draw_all(D,out);
report=struct('run_label',runLabel, ...
 'actual_matlab',version,'figures',numel(items),'elapsed_seconds',toc,'source_run',D.run, ...
 'source_statistics',D.stats,'population','historical manufacturer archive; complete-block internal evaluation', ...
 'formal_source_cache_key',D.execution.cache_key,'items',{items});
ff_writejson(fullfile(out,'figure_run_summary.json'),report);
ff_writejson(fullfile(here,'latest_figure_run.json'),report);
ff_manifest(here,out,D);
end
function D=ff_load(stage,runLabel)
D=struct('stage',stage,'project',fileparts(stage),'run',fullfile(stage,'results',runLabel),'runLabel',runLabel);
assert(isfile(fullfile(D.run,'run_summary.json')),'FF:Incomplete','Missing formal completion record.');
D.execution=jsondecode(fileread(fullfile(D.run,'run_summary.json')));
assert(strcmp(D.execution.scope,'formal')&&D.execution.fold_model_pairs==34&&string(D.execution.run_label)==runLabel);
frozenPath=fullfile(stage,'config',runLabel+"_frozen_execution.json");
frozen=jsondecode(fileread(frozenPath));assert(strcmp(frozen.cache_key,D.execution.cache_key));D.cfg=frozen.configuration;
D.stats=fullfile(stage,'postprocess','results',runLabel);
q=jsondecode(fileread(fullfile(D.stats,'statistics_run_summary.json')));
assert(string(q.run_label)==runLabel);
assert(isfield(q,'statistical_method')&&strcmp(q.statistical_method,'grouped_statistics'),'FF:AccountingVersion','Deployment-cohort accounting grouped_statistics is required.');
D.energy_only_path=fullfile(stage,'energy_only_baseline','results',runLabel);
energyGate=fullfile(D.energy_only_path,'execution_summary.json');
assert(isfile(energyGate),'FF:EnergySupplementIncomplete','Completed energy-only byte measurements are required.');
eq=jsondecode(fileread(energyGate));
assert(string(eq.run_label)==runLabel&&eq.records==1344&&eq.combinations==4);
D.energy_only_summary=ff_read(fullfile(D.energy_only_path,'energy_only_summary.csv'));
D.energy_only_records=ff_read(fullfile(D.energy_only_path,'energy_only_records.csv'));
assert(height(D.energy_only_summary)==4&&height(D.energy_only_records)==1344);
assert(all(D.energy_only_summary.records==336&D.energy_only_summary.groups==102&D.energy_only_summary.blocks==17));
D.summary=ff_read(fullfile(D.stats,'method_summary_all_views.csv'));
D.ci=ff_read(fullfile(D.stats,'paired_block_bootstrap_ci.csv'));
D.selected=ff_read(fullfile(D.stats,'selected_records_primary_sensitivity.csv'));
D.groups=ff_read(fullfile(D.stats,'group_outcomes_primary_m5.csv'));
D.storage=ff_read(fullfile(D.stats,'storage_baselines.csv'));
D.verify=ff_read(fullfile(D.stats,'formal_numerical_verification.csv'));
D.energy=ff_read(fullfile(D.stats,'energy_calibrated_records_m3.csv'));
D.loo=ff_read(fullfile(D.stats,'leave_one_block_out_m3.csv'));
allT={};allE={};D.sources=string({frozenPath,fullfile(D.run,'run_summary.json'),energyGate, ...
 fullfile(D.energy_only_path,'energy_only_summary.csv'),fullfile(D.energy_only_path,'energy_only_records.csv'), ...
 fullfile(D.energy_only_path,'input_code_sha256.csv'),fullfile(stage,'energy_only_baseline','run_energy_only_baseline.m'), ...
 fullfile(stage,'energy_only_baseline','energy_only_measure.m'),fullfile(stage,'config','analysis_config.json')});
for mo=string(D.cfg.models(:))'
 files=dir(fullfile(D.run,mo,'*','test_metrics.csv'));assert(numel(files)==17);
 for k=1:numel(files)
  p=fullfile(files(k).folder,files(k).name);T=ff_read(p);assert(all(T.role=="test")&&all(T.model==mo));
  assert(all(T.fold_id==T.validation_block));allT{end+1}=T;
  ep=fullfile(files(k).folder,'energy_calibration_decisions.csv');E=ff_read(ep);
  E.model=repmat(mo,height(E),1);E.fold_id=repmat(T.fold_id(1),height(E),1);allE{end+1}=E;
  D.sources=[D.sources,string(p),string(ep)];
 end
end
D.all=vertcat(allT{:});D.decisions=vertcat(allE{:});
D.base=D.all(D.all.model=="multilevel54"&D.all.method=="PCA"&D.all.summary=="axis"&D.all.rank==1&D.all.m==3,:);
assert(height(D.base)==336&&numel(unique(D.base.record_id))==336&&numel(unique(D.base.group_id))==102);
assert(numel(unique(D.base.validation_block))==17);
assert(height(D.summary(D.summary.analysis=="m3_primary",:))==16);
assert(~any(D.verify.interval_violations_above_tolerance|D.verify.bound_violations_above_tolerance|D.verify.set_violations));
D.folds=ff_read(fullfile(D.project,'partition','planned_validation_folds.csv'));
D.observations=ff_read(fullfile(D.project,'recovery','candidate_observations_1p0m.csv'));
D.sources=[D.sources,string(fullfile(D.project,'partition','planned_validation_folds.csv')), ...
 string(fullfile(D.project,'recovery','candidate_observations_1p0m.csv')), ...
 string(fullfile(stage,'mechanics','physical_member_geometry_224.csv')),string(fullfile(stage,'mechanics','physical_geometry_provenance.json'))];
for id=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"]
 q=D.base(D.base.record_id==id,:);assert(height(q)==1);
 D.sources=[D.sources,string(fullfile(stage,'cache','cases',runLabel,'multilevel54',q.fold_id,'test',id+".mat")), ...
  string(fullfile(stage,'cache','truth','multilevel54',id+".mat"))];
end
D.layout_only=false;
end
function ff_manifest(here,out,D)
paths=D.sources(:);more=dir(fullfile(D.stats,'*.csv'));
for j=1:numel(more),paths(end+1)=string(fullfile(more(j).folder,more(j).name));end
code=[dir(fullfile(here,'*.m'));dir(fullfile(here,'*.py'))];for j=1:numel(code),paths(end+1)=string(fullfile(code(j).folder,code(j).name));end
paths(end+1)=string(fullfile(D.stats,'statistics_run_summary.json'));
paths(end+1)=string(fullfile(here,'run_formal_figures.m'));paths=unique(paths,'stable');
hashes=strings(size(paths));for j=1:numel(paths),hashes(j)=ff_hash(paths(j));end
writetable(table(paths,hashes,'VariableNames',{'path','sha256'}),fullfile(out,'figure_source_sha256.csv'));
end
