function decompose_information_rank_effects()
here=fileparts(mfilename('fullpath'));out=fullfile(here,'results');
R=readtable(fullfile(out,'exponent_rank_confound_records.csv'),'Delimiter',',','TextType','string');
key=@(X)X.record_id+"|"+X.model+"|"+X.method;
A=R(R.summary=="axis",:);[ok,ix]=ismember(key(R),key(A));assert(all(ok));A=A(ix,:);
rows=cell(0,1);maxResidual=0;
for target=["field","control"]
 common="m5_fixed_axis_rank_"+target+"_bound"; own="m5_own_m3_rank_"+target+"_bound";
 baseline=A.(common); information=R.(common)-baseline;selection=R.(own)-R.(common);total=R.(own)-baseline;
 residual=total-information-selection;maxResidual=max(maxResidual,max(abs(residual)));
 assert(all(information<=1e-10.*max(1,abs(baseline))));assert(all(abs(residual)<=1e-13.*max(1,abs(total))));
 R.(target+"_baseline_bound")=baseline;R.(target+"_information_effect")=information;R.(target+"_selection_effect")=selection;R.(target+"_total_effect")=total;R.(target+"_identity_residual")=residual;
 for model=["single6","multilevel54"],for method=["PCA","response_POD"],for summary=["axis","joint8","axis_anchor16","joint8_anchor16"]
  mask=R.model==model&R.method==method&R.summary==summary;V=R(mask,:);[g,~]=findgroups(V.group_id);a=information(mask);b=selection(mask);c=total(mask);
  row=struct('model',model,'method',method,'summary',summary,'target',target,'records',height(V),'group_equal_mean_information_effect',mean(splitapply(@mean,a,g)),'group_equal_mean_selection_effect',mean(splitapply(@mean,b,g)),'group_equal_mean_total_effect',mean(splitapply(@mean,c,g)),'information_negative_records',sum(a< -1e-10),'selection_positive_records',sum(b>1e-10),'selection_negative_records',sum(b< -1e-10),'total_positive_records',sum(c>1e-10),'maximum_abs_identity_residual',max(abs(residual(mask))));rows{end+1}=row;
 end,end,end
end
writetable(R,fullfile(out,'paired_information_selection_decomposition_records.csv'));writetable(struct2table([rows{:}]),fullfile(out,'paired_information_selection_decomposition_summary.csv'));
report=struct('status','PASS_EXACT_PAIRED_DECOMPOSITION','matlab_version',version,'record_interface_rows',height(R),'bound_targets',2,'maximum_abs_identity_residual',maxResidual,'input_sha256',hashfile(fullfile(out,'exponent_rank_confound_records.csv')),'script_sha256',hashfile([mfilename('fullpath') '.m']));
fid=fopen(fullfile(out,'paired_decomposition_matlab_verification.json'),'w');fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));fclose(fid);disp(report);
end
function h=hashfile(path)
md=java.security.MessageDigest.getInstance('SHA-256');f=fopen(path,'rb');c=onCleanup(@()fclose(f));while ~feof(f),md.update(fread(f,1048576,'*uint8'));end;h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
