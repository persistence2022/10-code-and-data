function T=read_metrics(path)
opts=detectImportOptions(path,'TextType','string');
textColumns=intersect({'record_id','model','fold_id','role','group_id','validation_block','family','dlc','direction','method','summary'},opts.VariableNames);
opts=setvartype(opts,textColumns,'string');T=readtable(path,opts);
end
