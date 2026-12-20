function T=ff_read(path)
o=detectImportOptions(path,'TextType','string');
names=intersect({'record_id','run_id','model','fold_id','test_block','calibration_block','role','status','exposure','group_id','block_id','validation_block','family','dlc','direction','method','summary','analysis','reference','scheme','metric','baseline'},o.VariableNames);
o=setvartype(o,names,'string');T=readtable(path,o);
for name={'selected','certified','actual_pass','set_violation','calibration_all_pass','certified_compression','actual_pass_compression','compressed'}
 if ismember(name{1},T.Properties.VariableNames)&&~isnumeric(T.(name{1}))&&~islogical(T.(name{1}))
  T.(name{1})=ismember(lower(string(T.(name{1}))),["true","1"]);
 end
end
if ismember('reference',T.Properties.VariableNames),T.reference(ismissing(T.reference))="";end
end
