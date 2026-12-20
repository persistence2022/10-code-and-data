function result=run_extension_review(action,requestPath)
if nargin<1,action='check';end
here=fileparts(mfilename('fullpath'));
switch string(action)
 case "check"
  project=fileparts(here);
  computation=fullfile(project,'reproduction','computation');
  addpath(computation);
  local=reproduction_rehash_table(fullfile(computation,'local_dependencies.csv'),computation,'relative_path');
  required=reproduction_rehash_table(fullfile(computation,'required_dependencies.csv'),project,'project_relative_path');
  files={fullfile(here,'source_reuse','executed','paired_source_benchmark.csv'); ...
    fullfile(here,'matched_rank','results','same_rank_information_order.csv'); ...
    fullfile(here,'exact_sets','results','selected_exact_sets.csv'); ...
    fullfile(here,'costs','results','cost_summary.csv')};
  counts=zeros(numel(files),1);
  for i=1:numel(files)
   assert(isfile(files{i}),'Extension:MissingScientificData','Missing scientific results file %s',files{i});
   T=readtable(files{i},'VariableNamingRule','preserve');
   assert(height(T)>0,'Extension:EmptyScientificData','Empty scientific results file %s',files{i});
   counts(i)=height(T);
  end
  result=struct('status','PASS_SCIENTIFIC_DEPENDENCIES','actual_matlab',version, ...
    'local_dependencies',local,'required_dependencies',required,'scientific_result_rows',counts, ...
    'scope','SHA-256 checks for registered dependencies and nonempty scientific comparison tables');
  disp(jsonencode(result,PrettyPrint=true));
 case "source-request"
  assert(nargin==2&&isfile(requestPath),'Provide an existing request JSON.');
  addpath(fullfile(here,'source_reuse'));
  encode_source_request_exact(requestPath);
  result=struct('status','SOURCE_REQUEST_RETURNED','scope','See fresh output execution identity and expected-SHA checks.');
 otherwise
  error('extension:Action','Action must be check or source-request.');
end
end
