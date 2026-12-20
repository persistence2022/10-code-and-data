function report=reproduction_smoke(here,project,out,cfg,prep,protocol)
rng(protocol.seed,'twister');s2=fullfile(project,'analysis');
eopts=struct('m',cfg.exponents(:)','joint',true);
opts=struct('chunk_size',cfg.stress_chunk_locations,'numerical_budget',cfg.numerical_budget, ...
 'tau',cfg.nearcritical_tau,'field_tolerance',cfg.field_tolerance,'control_tolerance',cfg.control_tolerance);
r=cert_rf_root([0;1;0],[3 5]);assert(isequal(r,[1 1]));
assert(isequal(cert_rf_root([10;11;10],[3 5]),r));
assert(isequal(cert_rf_root([0;-2;0],[3 5]),2*r));
fixtureLo={[0],[1],[.95;0],[1;1]};fixtureHi={[0],[4],[1;1],[1;1]};
for z=1:numel(fixtureLo)
 [inn,outer]=exact_exact_nearcritical_sets(fixtureLo{z},fixtureHi{z},.05);
 if z<=2,assert(inn&&outer);end
 assert(all(~inn|outer));
end
rows={};sources={};fits={};referenceRows={};packetRows={};decoderCalls=0;scalarChecks=0;
maxTruthDifference=0;maxScoreDifference=0;pointChecks=0;began=tic;
multi=load(fullfile(s2,'mechanics','multistation_operator_midpoint.mat'),'H');
for ri=1:numel(protocol.records)
 spec=protocol.records(ri);id=char(spec.record_id);fold=string(spec.fold);
 rawPath=fullfile(project,spec.raw_lts);fid=fopen(rawPath,'rt');assert(fid>=0);
 rawCleanup=onCleanup(@()fclose(fid));header=cell(4,1);for j=1:4,header{j}=fgetl(fid);end
 [A,n]=fscanf(fid,'%f',[55 Inf]);A=A';clear rawCleanup;
 assert(n==numel(A)&&isequal(size(A),[spec.expected_samples 55])&&all(isfinite(A),'all')&&all(diff(A(:,1))>0));
 units=string(regexp(strtrim(header{4}),'\s+','split'));
 expectedUnits=["s",repmat(["Nm","Nm","Nm","N","N","N"],1,9)];
 assert(isequal(units,expectedUnits),'Reproduction:OriginalUnits','Unexpected original LTS units.');
 numericSHA=reproduction_sha256(typecast(A(:),'uint8'));assert(strcmp(numericSHA,spec.expected_numeric_sha256));
 record=struct('q',A(:,[53 54 55 50 51 52]),'q_multi',A(:,reshape([5 6 7 2 3 4]'+6*(0:8),1,[])), ...
  'T',A(end,1)-A(1,1),'dt',median(diff(A(:,1))),'t0',A(1,1),'record_id',id,'record_sha256',numericSHA);
 record.mu=mean(record.q,1);record.mu_multi=mean(record.q_multi,1);
 cached=load(fullfile(s2,'cache','records',[id '.mat']));
 for field={'q','mu','q_multi','mu_multi','T','dt','t0','record_sha256'}
  assert(isequal(record.(field{1}),cached.(field{1})),'Reproduction:RawIdentity','Raw/cache mismatch: %s %s',id,field{1});
 end
 sources{end+1}=struct('record_id',string(id),'raw_file',string(spec.raw_lts),'numeric_sha256',string(numericSHA), ...
  'samples',size(A,1),'duration_s',record.T,'raw_source_numeric_values',numel(A),'cached_channel_values_exact',numel(record.q)+numel(record.q_multi), ...
  'original_units_verified',true,'raw_cache_means_and_time_exact',true);
 clear A cached;
 for mi=1:numel(protocol.models)
  model=char(protocol.models{mi});
  if strcmp(model,'single6'),q=record.q-record.mu;H=prep.H;C=prep.C;else,q=record.q_multi-record.mu_multi;H=multi.H/1e6;C=prep.Cmulti;end
  [N,d]=size(q);eopts.T=record.T;
  old=load(fullfile(s2,'results','evaluation',model,char(fold),'training_fit.mat'),'fit');fit=old.fit;
  F=prep.F;train=ismember(prep.M.run_id,F.run_id(F.fold_id==fold&F.role=="train"));
  groups=unique(prep.M.group_id(train));Ct=zeros(d);
  for group=groups',Ct=Ct+mean(C(:,:,train&prep.M.group_id==group),3)/numel(groups);end
  Ct=(Ct+Ct')/2;
  fitDifference=max(abs(Ct-fit.Ctrain),[],'all')/max(max(abs(fit.Ctrain),[],'all'),realmin);
  assert(fitDifference<=1e-12&&fit.train_groups==numel(groups)&&fit.train_records==sum(train));
  rebuiltAnchors=cert_select_anchors(H,Ct,cfg.anchors);
  assert(isequal(rebuiltAnchors.indices,fit.anchors.indices));
  assert(any(F.fold_id==fold&F.run_id==string(id)&F.role=="test_internal")&&~ismember(string(id),prep.M.run_id(train)));
  fits{end+1}=struct('record_id',string(id),'model',string(model),'fold_id',fold,'training_records',sum(train),'training_groups',numel(groups), ...
   'Ctrain_scaled_max_difference',fitDifference,'anchor_indices_recomputed_exact',true);
  t=tic;roots=zeros(size(H,1),numel(cfg.exponents));
  for a=1:cfg.stress_chunk_locations:size(H,1)
   ix=a:min(a+cfg.stress_chunk_locations-1,size(H,1));roots(ix,:)=cert_rf_root(q*H(ix,:)',cfg.exponents(:)');
  end
  truth=struct('roots',roots,'J',roots.^(cfg.exponents(:)')/record.T,'compute_seconds',toc(t), ...
   'record_id',id,'model',model,'source','new computation from independently parsed raw LTS','cache_hit',false);
  oldTruth=load(fullfile(s2,'cache','truth',model,[id '.mat']),'full');
  referenceDifference=max(abs(truth.J-oldTruth.full.J)./max(max(oldTruth.full.J,[],1),realmin),[],'all');
  assert(referenceDifference<=protocol.criteria.reference_relative_peak_difference_max);
  maxTruthDifference=max(maxTruthDifference,referenceDifference);
  referenceRows{end+1}=struct('record_id',string(id),'model',string(model),'points',size(H,1),'exponents',2, ...
   'fresh_compute_seconds',truth.compute_seconds,'old_truth_used_only_for_comparison',true,'relative_peak_difference',referenceDifference);
  modelOut=fullfile(out,id,model);mkdir(modelOut);save(fullfile(modelOut,'fresh_truth.mat'),'truth','-v7');
  [anchorPacket,anchorTiming]=cert_encode_anchors(q,H,fit.anchors,record.T,cfg.exponents(:)');
  oldMetrics=readtable(fullfile(s2,'cache','cases','evaluation',model,char(fold),'test',[id '_metrics.csv']),'Delimiter',',','TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
  ranks=[protocol.compressed_ranks.(model),d];
  for bi=1:2
   B=fit.methods{bi}.B;method=string(fit.methods{bi}.name);assert(method==string(protocol.basis_methods{bi}));
   assert(all(ismember(ranks,fit.methods{bi}.ranks)));
   public=struct('H',H,'B',B,'G',fit.methods{bi}.G);
   Gdifference=max(abs(public.G-H*B),[],'all')/max(max(abs(public.G),[],'all'),realmin);assert(Gdifference<=1e-12);
   [reusable,prepareTiming]=cert_prepare_source_exact(q,B,eopts,ranks);
   for k=ranks
    [originalPacket,originalTiming]=cert_encode(q,B,k,eopts);packet=cert_encode_reuse_exact(reusable,k);
    assert(isequaln(originalPacket,packet),'Reproduction:PacketMismatch','Original/reused packet fields differ.');
    stem=sprintf('%s_rank_%02d',char(method),k);wirePath=fullfile(modelOut,[stem '_wire.mat']);
    save(wirePath,'packet','-v6');wire=load(wirePath,'packet');assert(isequaln(wire.packet,packet));
    decoded=cert_decode(wire.packet,public,opts);decoderCalls=decoderCalls+1;
    enhanced=cert_apply_anchors(wire.packet,public,decoded,anchorPacket,opts);
    oldBounds={decoded.axis,decoded.joint,enhanced.axis,enhanced.joint};exactBounds=cell(1,4);
    packetRows{end+1}=struct('record_id',string(id),'model',string(model),'method',method,'rank',k,'identity',k==d, ...
     'packet_fields_exact',true,'wire_roundtrip_exact',true,'maximum_numeric_packet_difference',0,'fresh_receiver_seconds',decoded.decode_seconds);
    for si=1:4
     summary=string(protocol.summary_modes{si});b=oldBounds{si};
     exact=cert_box_decisions_exact(decoded.predJ,b.lower,b.upper,opts);exactBounds{si}=exact;
     for name={'field_bound','control_bound','selected_index','accepted','lower','upper','outer'}
      assert(isequaln(exact.(name{1}),b.(name{1})),'Reproduction:ChangedScalar','Exact set query altered %s',name{1});
     end
     scalarChecks=scalarChecks+1;
     assert(all(~b.inner|exact.inner,'all')&&all(sum(exact.inner&~b.inner,1)<=1));
     scores=fatigue.score(decoded.predJ,exact,truth.J,cfg.nearcritical_tau);
     oldScores=fatigue.score(decoded.predJ,b,truth.J,cfg.nearcritical_tau);
     for mm=1:2
      m=cfg.exponents(mm);sc=scores{mm};osc=oldScores{mm};
      ref=oldMetrics(oldMetrics.method==method&oldMetrics.summary==summary&oldMetrics.rank==k&oldMetrics.m==m,:);assert(height(ref)==1);
      names=fieldnames(osc);delta=0;
      for z=1:numel(names)
       name=names{z};v=double(osc.(name));w=double(ref.(name));
       if isinf(v)||isinf(w),assert(isequal(v,w));else,delta=max(delta,abs(v-w)/max(1,abs(w)));end
      end
      assert(delta<=protocol.criteria.score_comparison_scaled_absolute_difference_max,'Reproduction:ScoreMismatch','Fresh same-rank score differs: %s %s %s %d',id,model,method,k);
      maxScoreDifference=max(maxScoreDifference,delta);
      assert(sc.max_interval_violation<=cfg.verification_violation_tolerance_relative_peak&&sc.bound_violation<=cfg.verification_violation_tolerance_relative_peak&&~sc.set_violation);
      if k==d,assert(sc.field_error<=protocol.criteria.identity_field_error_max);end
      pointChecks=pointChecks+size(H,1);
      row=struct('record_id',string(id),'model',string(model),'method',method,'summary',summary,'rank',k,'m',m,'points',size(H,1),'samples',N,'duration_s',record.T, ...
       'same_rank_original_score_scaled_max_difference',delta,'old_inner_count',sum(b.inner(:,mm)), ...
       'added_guaranteed_points',sum(exact.inner(:,mm)&~b.inner(:,mm)),'scalar_decisions_unchanged',true,'identity_fallback',k==d);
      for z=1:numel(names),row.(names{z})=sc.(names{z});end
      rows{end+1}=row;
     end
    end
    save(fullfile(modelOut,[stem '_fresh_receiver_and_sets.mat']),'decoded','enhanced','exactBounds','anchorPacket','anchorTiming','prepareTiming','originalTiming','-v7');
    fprintf('FRESH %s %s %s rank=%d/%d %.1f s\n',id,model,method,k,d,toc(began));
   end
  end
 end
end
R=struct2table([rows{:}]);writetable(R,fullfile(out,'fresh_scores.csv'));
writetable(struct2table([sources{:}]),fullfile(out,'raw_source_checks.csv'));
writetable(struct2table([fits{:}]),fullfile(out,'training_split_fit_checks.csv'));
writetable(struct2table([referenceRows{:}]),fullfile(out,'fresh_reference_comparisons.csv'));
writetable(struct2table([packetRows{:}]),fullfile(out,'fresh_packet_comparisons.csv'));
assert(height(R)==protocol.expected_score_rows&&decoderCalls==protocol.expected_decoder_calls&&numel(referenceRows)==protocol.expected_truth_fields);
report=struct('status','PASS_FRESH_RAW_TO_DECISION_SMOKE','raw_records',numel(sources),'models',2,'basis_methods',2,'summary_interfaces',4, ...
 'exponents',[3 5],'fresh_reference_fields',numel(referenceRows),'fresh_decoder_calls',decoderCalls,'fresh_packet_exact_comparisons',numel(packetRows), ...
 'score_rows',height(R),'point_exponent_score_checks',pointChecks,'scalar_query_checks',scalarChecks, ...
 'maximum_reference_relative_peak_difference',maxTruthDifference,'maximum_score_scaled_difference',maxScoreDifference, ...
 'max_interval_violation',max(R.max_interval_violation),'max_bound_violation',max(R.bound_violation),'set_violations',sum(R.set_violation), ...
 'fresh_inner_additions',sum(R.added_guaranteed_points),'raw_source_arrays_means_time_exact',true, ...
 'truth_cache_read_for_output',false,'old_truth_read_for_comparison',true,'old_case_result_read_for_output',false, ...
 'train_fit_reused_after_covariance_anchor_recheck',true,'numerical_seconds',toc(began), ...
 'scope',protocol.evaluation_scope);
end
