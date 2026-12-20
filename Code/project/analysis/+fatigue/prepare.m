function prep=prepare(p)
t=tic;
M=fatigue.read_manifest(fullfile(p.recovery,'reconstruction_manifest.csv'));
F=fatigue.read_manifest(fullfile(p.partition,'planned_validation_folds.csv'));
Hfile=fullfile(p.recovery,'candidate_nominal_H_1p0m.csv');
H=readmatrix(Hfile)/1e6;
assert(isequal(size(H),[5376 6]) && all(isfinite(H),'all'));
source=struct('manifest_sha256',fatigue.sha256(fullfile(p.recovery,'reconstruction_manifest.csv'),'file'), ...
    'folds_sha256',fatigue.sha256(fullfile(p.partition,'planned_validation_folds.csv'),'file'), ...
    'H_sha256',fatigue.sha256(Hfile,'file'),'source_units','s,N,Nm', ...
    'stress_units','MPa','channel_order',{{'Fx','Fy','Fz','Mx','My','Mz'}}, ...
    'source_coordinate','nacelle','source_quantity','Bladed integrated dynamic section resultants', ...
    'load_station_m',87.5,'model_scope','linear static nominal stress influence map; recovery audit separate');
files=unique(M.mat_file);filehash=cell(numel(files),1);
for i=1:numel(files),filehash{i}=fatigue.sha256(fullfile(p.raw,files(i)),'file');end
source.mat_files=cellstr(files);source.mat_sha256=filehash;
records=cell(height(M),1);C=zeros(6,6,height(M));Cmulti=zeros(54,54,height(M));qc=cell(height(M),1);loadedFile="";
for i=1:height(M)
    if loadedFile~=M.mat_file(i)
        clear loaded A q centered
        loaded=load(fullfile(p.raw,M.mat_file(i)));loadedFile=M.mat_file(i);
        fprintf('LOADED %s %.1fs\n',loadedFile,toc(t));
    end
    A=table2array(loaded.(M.mat_variable(i)));
    hash=fatigue.sha256(typecast(A(:),'uint8'));
    assert(strcmp(hash,M.matrix_sha256(i)),'Numeric source changed: %s',M.run_id(i));
    assert(size(A,2)==55 && all(isfinite(A),'all') && all(diff(A(:,1))>0));
    q=A(:,[53 54 55 50 51 52]);mu=mean(q,1);centered=q-mu;
    C(:,:,i)=(centered'*centered)/size(q,1);
    multicol=reshape([5 6 7 2 3 4]'+6*(0:8),1,[]);
    q_multi=A(:,multicol);mu_multi=mean(q_multi,1);centered_multi=q_multi-mu_multi;
    Cmulti(:,:,i)=(centered_multi'*centered_multi)/size(q_multi,1);
    T=A(end,1)-A(1,1);dt=median(diff(A(:,1)));t0=A(1,1);
    time_max_deviation=max(abs(A(:,1)-(t0+(0:size(A,1)-1)'*dt)));
    record_id=char(M.run_id(i));record_sha256=hash;source_mat_sha256=filehash{find(files==M.mat_file(i),1)};
    save(fullfile(p.records,[record_id '.mat']),'q','mu','q_multi','mu_multi','T','dt','t0', ...
        'record_id','record_sha256','source_mat_sha256','-v7');
    records{i}=struct('record_id',record_id,'sample_count',size(q,1),'duration_s',T, ...
        'dt_s',dt,'time0_s',t0,'time_max_deviation_s',time_max_deviation,'matrix_sha256',hash);
    qc{i}=struct('record_id',record_id,'matrix_matches_prior',true, ...
        'nonfinite_count',sum(~isfinite(A),'all'),'time_increasing',true, ...
        'sample_count',size(A,1),'duration_s',T,'time_max_deviation_s',time_max_deviation, ...
        'constant_channels',sum(max(q,[],1)==min(q,[],1)), ...
        'min_eigenvalue_covariance',min(eig((C(:,:,i)+C(:,:,i)')/2)));
    if mod(i,30)==0 || i==height(M),fprintf('PREPARE %d/%d %.1fs\n',i,height(M),toc(t));end
end
Q=struct2table([qc{:}]);writetable(Q,fullfile(p.results,'data_quality_all_records.csv'));
save(fullfile(p.cache,'prepared_inputs.mat'),'M','F','H','C','Cmulti','source','records','-v7');
prep=struct('status','EXECUTED_ALL_342_RECORDS','records',height(M), ...
    'points',size(H,1),'folds',numel(unique(F.fold_id)),'source',source, ...
    'matrix_mismatches',sum(~Q.matrix_matches_prior),'nonfinite_values',sum(Q.nonfinite_count), ...
    'elapsed_s',toc(t),'actual_matlab',version,'checked_at',char(datetime('now','TimeZone','Asia/Shanghai')));
fatigue.writejson(fullfile(p.results,'preparation_summary.json'),prep);
end
