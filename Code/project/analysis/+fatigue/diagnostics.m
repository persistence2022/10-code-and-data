function summary=diagnostics(model,prepared,p,cfg,identity,outfolder,parallel)
M=prepared.M;F=prepared.F;
diagnostic=ismember(M.run_id,unique(F.run_id(F.role=="diagnostic")));
indices=find(diagnostic);assert(numel(indices)==6);
fit=fatigue.fit_bases(M,model.C,model.H,~diagnostic,cfg);fit.test_record_count=numel(indices);
folder=fullfile(outfolder,model.id,'diagnostic_only');if ~isfolder(folder),mkdir(folder);end
fit.public_basis_bytes=zeros(1,numel(fit.methods));fit.public_basis_sha256=cell(1,numel(fit.methods));
for a=1:numel(fit.methods)
    public=struct('B',fit.methods{a}.B,'method',char(fit.methods{a}.name), ...
        'fold_id','diagnostic_only','model',model.id,'H_sha256',model.H_sha256, ...
        'anchor_indices',uint32(fit.anchors.indices),'input_dimension',model.dimension);
    path=fullfile(folder,['public_' char(fit.methods{a}.name) '.mat']);
    pkg=fatigue.public_package(path,public);
    fit.public_basis_bytes(a)=pkg.bytes;fit.public_basis_sha256{a}=pkg.sha256;
end
save(fullfile(folder,'training_fit.mat'),'fit','-v7');
done=cell(numel(indices),1);
if parallel
    parfor j=1:numel(indices)
        done{j}=fatigue.run_job(indices(j),model,fit,"diagnostic_only","diagnostic",p,cfg,identity);
    end
else
    for j=1:numel(indices)
        done{j}=fatigue.run_job(indices(j),model,fit,"diagnostic_only","diagnostic",p,cfg,identity);
    end
end
writetable(struct2table([done{:}]),fullfile(folder,'diagnostic_execution.csv'));
parts=cell(numel(indices),1);sel=parts;sel5=parts;
for j=1:numel(indices)
    base=fullfile(p.cache,'cases',identity.run_label,model.id,'diagnostic_only','diagnostic',char(M.run_id(indices(j))));
    parts{j}=fatigue.read_metrics([base '_metrics.csv']);sel{j}=fatigue.read_metrics([base '_selected_m3.csv']);
    sel5{j}=fatigue.read_metrics([base '_selected_m5_reselected.csv']);
end
writetable(vertcat(parts{:}),fullfile(folder,'diagnostic_metrics.csv'));
writetable(vertcat(sel{:}),fullfile(folder,'diagnostic_selected_m3.csv'));
writetable(vertcat(sel5{:}),fullfile(folder,'diagnostic_selected_m5_reselected.csv'));
summary=struct('model',model.id,'records',numel(indices),'training_records',fit.train_records, ...
    'included_in_formal_population_statistics',false,'status','EXECUTED');
fatigue.writejson(fullfile(folder,'diagnostic_summary.json'),summary);
end
