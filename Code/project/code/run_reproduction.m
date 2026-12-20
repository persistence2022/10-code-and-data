function result=run_reproduction(action,outputDirectory,projectRoot)
if nargin<1,action='verify';end
if nargin<3||isempty(projectRoot),projectRoot=fileparts(fileparts(mfilename('fullpath')));end
projectRoot=char(java.io.File(char(projectRoot)).getCanonicalPath());
if nargin<2||isempty(outputDirectory),outputDirectory=fullfile(tempdir,['fatigue_' char(action) '_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);end
outputDirectory=char(java.io.File(char(outputDirectory)).getCanonicalPath());
assert(~strcmpi(outputDirectory,projectRoot)&&~startsWith(lower(outputDirectory),[lower(projectRoot) filesep]),'Reproduction:Output','Choose an output directory outside the supplied project.');
assert(~isfolder(outputDirectory)&&~isfile(outputDirectory),'Reproduction:ExistingOutput','Choose a new output directory.');
entry=fullfile(projectRoot,'reproduction','computation');
assert(isfile(fullfile(entry,'compute_reproduction.m')),'Reproduction:Project','A complete project directory is required.');
oldPath=path;cleanup=onCleanup(@()path(oldPath));
addpath(entry,'-begin');
assert(strcmpi(char(java.io.File(which('compute_reproduction')).getCanonicalPath()),char(java.io.File(fullfile(entry,'compute_reproduction.m')).getCanonicalPath())),'Reproduction:Resolution','Unexpected entry resolution.');
result=compute_reproduction(action,outputDirectory);
end
