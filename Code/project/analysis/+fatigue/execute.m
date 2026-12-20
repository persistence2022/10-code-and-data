function summary=execute(p,mode)
addpath(fullfile(p.root,'certificate','src'));
cfg=jsondecode(fileread(fullfile(p.config,'analysis_config.json')));
cfg.exponents=cfg.exponents(:)';
prepared=load(fullfile(p.cache,'prepared_inputs.mat'));
prepared.M=fatigue.read_manifest(fullfile(p.recovery,'reconstruction_manifest.csv'));
prepared.F=fatigue.read_manifest(fullfile(p.partition,'planned_validation_folds.csv'));
M=prepared.M;F=prepared.F;
identity=fatigue.execution_identity(p,cfg,prepared,mode);cfg.cache_dependency=identity.cache_key;identity.M=M;
foldIDs=unique(F.fold_id,'stable');
if strcmp(mode,'smoke'),foldIDs=["1.2_v12";"2.4_v14";"6.4_v22"];end
if strcmp(mode,'smoke_final'),foldIDs="2.4_v14";end
assert(~any(ismissing(M.dlc)) && sum(ismember(M.dlc,["2.4A","2.4B","2.4C"]))==120);
outfolder=fullfile(p.results,identity.run_label);if ~isfolder(outfolder),mkdir(outfolder);end
pool=gcp('nocreate');
if isempty(pool) && cfg.initial_workers>1
    try,pool=parpool('Processes',cfg.initial_workers);
    catch problem
        fatigue.writejson(fullfile(outfolder,'parallel_start_fallback.json'),struct('message',problem.message,'fallback','serial'));
    end
end
parallel=~isempty(pool);runs=cell(0,1);began=tic;
for modelIndex=1:numel(cfg.models)
    model=fatigue.get_model(cfg.models{modelIndex},p,prepared,cfg);
    fprintf('MODEL %s; %d inputs; response rank %d\n',model.id,model.dimension,model.response_rank);
    for foldIndex=1:numel(foldIDs)
        fold=foldIDs(foldIndex);split=F(F.fold_id==fold,:);
        train=ismember(M.run_id,split.run_id(split.role=="train"));
        cal=find(ismember(M.run_id,split.run_id(split.role=="calibration")));
        test=find(ismember(M.run_id,split.run_id(split.role=="test_internal")));
        assert(~any(train(cal))&&~any(train(test))&&isempty(intersect(cal,test)));
        fit=fatigue.fit_bases(M,model.C,model.H,train,cfg);fit.test_record_count=numel(test);
        if startsWith(mode,'smoke')
            cal=cal(1);target=replace(fold,"1.2_v","DLC12d0v");target=replace(target,"2.4_v","DLC24Ad0v");target=replace(target,"6.4_v","DLC64d0v");
            test=test(M.run_id(test)==target+"s1");assert(numel(test)==1);
        end
        foldfolder=fullfile(outfolder,model.id,char(fold));if ~isfolder(foldfolder),mkdir(foldfolder);end
        fit.public_basis_bytes=zeros(1,numel(fit.methods));
        fit.public_basis_sha256=cell(1,numel(fit.methods));
        for m=1:numel(fit.methods)
            public=struct('B',fit.methods{m}.B,'method',char(fit.methods{m}.name), ...
                'fold_id',char(fold),'model',model.id,'H_sha256',model.H_sha256, ...
                'anchor_indices',uint32(fit.anchors.indices),'input_dimension',model.dimension);
            bytes=fatigue.public_package(fullfile(foldfolder,['public_' char(fit.methods{m}.name) '.mat']),public);
            fit.public_basis_bytes(m)=bytes.bytes;
            fit.public_basis_sha256{m}=bytes.sha256;
        end
        save(fullfile(foldfolder,'training_fit.mat'),'fit','-v7');
        calibrationFit=fatigue.calibration_fit(fit,cfg);
        for phase=1:2
            if phase==1,indices=cal;role="calibration";phaseFit=calibrationFit;
            else,indices=test;role="test";phaseFit=fit;end
            done=cell(numel(indices),1);
            if parallel
                parfor j=1:numel(indices)
                    done{j}=fatigue.run_job(indices(j),model,phaseFit,fold,role,p,cfg,identity);
                end
            else
                for j=1:numel(indices),done{j}=fatigue.run_job(indices(j),model,phaseFit,fold,role,p,cfg,identity);end
            end
            tasks=struct2table([done{:}]);writetable(tasks,fullfile(foldfolder,[char(role) '_execution.csv']));
            metricParts=cell(numel(indices),1);selectedParts=metricParts;m5Parts=metricParts;
            for j=1:numel(indices)
                base=fullfile(p.cache,'cases',identity.run_label,model.id,char(fold),char(role),char(M.run_id(indices(j))));
                metricParts{j}=fatigue.read_metrics([base '_metrics.csv']);
                selectedParts{j}=fatigue.read_metrics([base '_selected_m3.csv']);
                m5Parts{j}=fatigue.read_metrics([base '_selected_m5_reselected.csv']);
            end
            metrics=vertcat(metricParts{:});selected=vertcat(selectedParts{:});m5selected=vertcat(m5Parts{:});
            writetable(metrics,fullfile(foldfolder,[char(role) '_metrics.csv']));
            writetable(selected,fullfile(foldfolder,[char(role) '_selected_m3.csv']));
            writetable(m5selected,fullfile(foldfolder,[char(role) '_selected_m5_reselected.csv']));
            if phase==1
                chosen=fatigue.choose_energy(metrics,fit,cfg);
                writetable(chosen,fullfile(foldfolder,'energy_calibration_decisions.csv'));
                fatigue.writejson(fullfile(foldfolder,'calibration_freeze_before_test.json'), ...
                    struct('fold',char(fold),'model',model.id,'created_at',char(datetime('now','TimeZone','Asia/Shanghai')), ...
                    'selected_energy',table2struct(chosen(chosen.selected,:)),'test_results_used',false));
            end
            fprintf('%s %s %s %d records completed; elapsed %.1fs\n',model.id,fold,role,numel(indices),toc(began));
        end
        runs{end+1}=struct('model',model.id,'fold',char(fold),'calibration_records',numel(cal),'test_records',numel(test), ...
            'train_records',fit.train_records,'train_groups',fit.train_groups,'fit_seconds',fit.seconds, ...
            'regularized_eigenvalues',fit.regularized_eigenvalues);
        writetable(struct2table([runs{:}]),fullfile(outfolder,'fold_execution_progress.csv'));
    end
    if strcmp(mode,'formal') || strcmp(mode,'smoke_final')
        diagnosticSummary=fatigue.diagnostics(model,prepared,p,cfg,identity,outfolder,parallel);
        fprintf('%s six independent diagnostic records completed\n',model.id);
    end
end
summary=struct('status','EXECUTED','scope',char(mode),'run_label',identity.run_label, ...
    'cache_key',identity.cache_key,'actual_matlab',version,'elapsed_seconds',toc(began), ...
    'fold_model_pairs',numel(runs),'parallel',parallel,'workers',0, ...
    'numerical_budget','engineering forward allowance; not directed-rounding proof');
if parallel,summary.workers=pool.NumWorkers;summary.pool_class=class(pool);end
fatigue.writejson(fullfile(outfolder,'run_summary.json'),summary);
fatigue.writejson(fullfile(p.results,['latest_' char(mode) '_run.json']),summary);
end
