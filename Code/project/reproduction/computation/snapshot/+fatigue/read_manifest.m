function M=read_manifest(path)
opts=detectImportOptions(path,'TextType','string');
columns=intersect({'run_id','mat_file','mat_variable','dlc','family','group_id', ...
    'validation_block','direction_label','old_original_run_id','partition', ...
    'fold_id','test_block','calibration_block','block_id','role','status','exposure'},opts.VariableNames);
opts=setvartype(opts,columns,'string');M=readtable(path,opts);
if ismember('dlc',M.Properties.VariableNames)
    assert(~any(ismissing(M.dlc)) && sum(ismember(M.dlc,["2.4A","2.4B","2.4C"]))==120);
end
end
