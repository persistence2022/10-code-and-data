function p=paths(root)
if nargin==0,root=fileparts(fileparts(mfilename('fullpath')));end
p.root=root;p.project=fileparts(root);
p.raw=fullfile(p.project,'inputs','raw_loads');
p.recovery=fullfile(p.project,'recovery');
p.partition=fullfile(p.project,'partition');
p.direction=fullfile(p.project,'pilot');
p.cache=fullfile(root,'cache');p.records=fullfile(p.cache,'records');
p.results=fullfile(root,'results');p.logs=fullfile(root,'logs');
p.config=fullfile(root,'config');p.figures=fullfile(root,'figures');
for f=["cache","records","results","logs","config","figures"]
    if ~isfolder(p.(f)),mkdir(p.(f));end
end
end
