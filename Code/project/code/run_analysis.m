function run_analysis(action, projectRoot, isolatedCopyAcknowledgement)
if nargin < 1, action = 'audit'; end
action = lower(string(action));
allowed = ["audit","prepare","validate","smoke","smoke_final", ...
    "formal","statistics","archive","figures","all"];
assert(isscalar(action) && ismember(action,allowed), ...
    'Supplement:Action','Unsupported analysis action.');
explicitRoot = nargin >= 2 && ~isempty(projectRoot);
if ~explicitRoot, projectRoot = locateProject(fileparts(mfilename('fullpath'))); end
assert((ischar(projectRoot)||(isstring(projectRoot)&&isscalar(projectRoot))) && isfolder(projectRoot), ...
    'Supplement:ProjectRoot','projectRoot must be an existing directory.');
projectRoot = char(java.io.File(char(projectRoot)).getCanonicalPath());
analysisDir = fullfile(projectRoot,'analysis');
assert(isfile(fullfile(analysisDir,'run_pipeline.m')), ...
    'Supplement:ProjectRoot','The complete project analysis entry is required.');
if action ~= "audit"
    assert(explicitRoot && nargin >= 3 && strcmp(string(isolatedCopyAcknowledgement),"ISOLATED_REPRODUCTION_COPY"), ...
        'Supplement:IsolatedCopy','Analysis requires an explicit isolated copy and acknowledgement ISOLATED_REPRODUCTION_COPY.');
    wrapperRoot = locateProjectOptional(fileparts(mfilename('fullpath')));
    if ~isempty(wrapperRoot)
        wrapperRoot = char(java.io.File(wrapperRoot).getCanonicalPath());
        assert(~strcmpi(projectRoot,wrapperRoot), ...
            'Supplement:IsolatedCopy','Run mutating analysis in a separate project copy, not the tree containing this wrapper.');
    end
end
if ismember(action,["formal","all"])
    folders = {fullfile(analysisDir,'results'),fullfile(analysisDir,'cache','cases')};
    for k=1:numel(folders)
        existing = dir(fullfile(folders{k},'formal_*'));
        assert(isempty(existing), 'Supplement:ExistingFormal', ...
            'The isolated copy contains formal results or case checkpoints. Prepare a fresh copy without derived formal outputs.');
    end
    assert(~isfile(fullfile(analysisDir,'results','latest_formal_run.json')), ...
        'Supplement:ExistingFormal','Existing formal output pointer must be preserved; use a fresh isolated copy.');
end
oldPath=path; cleanup=onCleanup(@()path(oldPath));
addpath(analysisDir,'-begin');
resolved=char(java.io.File(which('run_pipeline')).getCanonicalPath());
expected=char(java.io.File(fullfile(analysisDir,'run_pipeline.m')).getCanonicalPath());
assert(strcmpi(resolved,expected),'Supplement:Resolution','Unexpected scientific entry resolution.');
run_pipeline(char(action));
end
function root=locateProject(start)
root=locateProjectOptional(start);
assert(~isempty(root),'Supplement:ProjectRoot','Supply projectRoot explicitly for the complete project tree.');
end
function root=locateProjectOptional(start)
candidate=start; root='';
for depth=1:8
    if isfile(fullfile(candidate,'analysis','run_pipeline.m'))
        root=candidate; return
    end
    parent=fileparts(candidate);
    if strcmp(parent,candidate), break; end
    candidate=parent;
end
end
