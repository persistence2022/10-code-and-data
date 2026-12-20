function run_model_batch(names)
here=fileparts(mfilename('fullpath'));root=fileparts(here);
if nargin==0,names={'paper_tower_baseline_2p0m'};end
names=cellstr(string(names));
for k=1:numel(names)
    name=names{k};fprintf('\nSTART %s\n',name);
    modelPath=fullfile(root,'parameters',[name,'.json']);
    solve_whole_tower(modelPath,fullfile(here,'results',name));
end
end
