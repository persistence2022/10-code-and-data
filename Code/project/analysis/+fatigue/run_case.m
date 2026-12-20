function result=run_case(i,model,fit,fold,role,p,cfg,identity)
clock=tic;M=identity.M;id=char(M.run_id(i));
casefolder=fullfile(p.cache,'cases',identity.run_label,model.id,char(fold),char(role));
if ~isfolder(casefolder),mkdir(casefolder);end
destination=fullfile(casefolder,[id '.mat']);
if isfile(destination)
    s=load(destination,'result');
    if strcmp(s.result.cache_key,identity.cache_key)
        result=s.result;result.cache_hit=true;
        exports={result.metrics,result.selected,result.selected_m5_reselected};
        suffixes={'_metrics.csv','_selected_m3.csv','_selected_m5_reselected.csv'};
        for v=1:3
            target=fullfile(casefolder,[id suffixes{v}]);
            if ~isfile(target),writetable(exports{v},target);end
        end
        return;
    end
end
scratch=fullfile(casefolder,[id '_scratch']);if ~isfolder(scratch),mkdir(scratch);end
loadstart=tic;
record=load(fullfile(p.records,[id '.mat']),model.q_field,model.mean_field,'T','dt','t0','record_id','record_sha256');
qraw=record.(model.q_field);mu=record.(model.mean_field);q=qraw-mu;
record.q_centered=q;load_seconds=toc(loadstart);[N,d]=size(q);H=model.H;
full=fatigue.truth(record,model,p,cfg);
envelope=struct('version','cycle_packet ','record_id',id,'model',model.id, ...
    'fold_id',char(fold),'H_sha256',model.H_sha256,'execution_sha256',identity.cache_key, ...
    'samples',N,'channels',d,'time0_s',record.t0,'step_s',record.dt,'duration_s',record.T, ...
    'mean_source_components',mu,'source_matrix_sha256',record.record_sha256, ...
    'stress_units','MPa','target_exponents',cfg.exponents(:)', ...
    'centering','record mean removed; additive constants do not change range target');
fullpath=fullfile(scratch,'FULL.mat');
fullpkg=fatigue.measure_package(fullpath,struct('q',qraw,'envelope',envelope),true);
zipstart=tic;zip(fullfile(scratch,'FULL.zip'),{'FULL.mat'},scratch);zip_seconds=toc(zipstart);
z=dir(fullfile(scratch,'FULL.zip'));zip_bytes=z.bytes;delete(fullpath);delete(fullfile(scratch,'FULL.zip'));
fieldpkg=fatigue.measure_package(fullfile(scratch,'RF_FIELD.mat'),struct('J',full.J,'envelope',envelope),false);
nullBaseline=fatigue.nullspace_baseline(qraw,q,H,full,envelope,scratch,cfg.exponents(:)');
[apacket,atiming]=cert_encode_anchors(q,H,fit.anchors,record.T,cfg.exponents(:)');
opts=struct('chunk_size',cfg.stress_chunk_locations,'numerical_budget',cfg.numerical_budget, ...
    'tau',cfg.nearcritical_tau,'field_tolerance',cfg.field_tolerance,'control_tolerance',cfg.control_tolerance);
eopts=struct('T',record.T,'m',cfg.exponents(:)','joint',true);
modeNames=["axis","joint8","axis_anchor16","joint8_anchor16"];
rows=cell(0,1);selected=cell(2,4);selected_m5=cell(2,4);fields=cell(2,4);
fullDecode=[];fullTiming=[];common=struct('record_id',string(id),'model',string(model.id), ...
    'fold_id',string(fold),'role',string(role),'group_id',M.group_id(i), ...
    'validation_block',M.validation_block(i),'family',M.family(i),'dlc',M.dlc(i), ...
    'wind_speed',M.wind_speed_label(i),'direction',M.direction_label(i),'samples',N,'duration_s',record.T);
for methodIndex=1:numel(fit.methods)
    method=fit.methods{methodIndex};B=method.B;public=struct('H',H,'B',B,'G',method.G);
    packetEnvelope=envelope;packetEnvelope.basis_method=char(method.name);
    packetEnvelope.public_basis_sha256=fit.public_basis_sha256{methodIndex};
    prefixEncoder=zeros(1,4);prefixReceiver=zeros(1,4);
    for r=1:numel(method.ranks)
        k=method.ranks(r);
        [packet,etime]=cert_encode(q,B,k,eopts);
        receiverPath=fullfile(scratch,'receiver_input.mat');
        save(receiverPath,'packet','-v6');
        received=load(receiverPath,'packet');delete(receiverPath);
        if k==d && ~isempty(fullDecode)
            out=fullDecode;etime=fullTiming;
        else
            out=cert_decode(received.packet,public,opts);
            if k==d,fullDecode=out;fullTiming=etime;end
        end
        enhanced=cert_apply_anchors(received.packet,public,out,apacket,opts);
        bounds={out.axis,out.joint,enhanced.axis,enhanced.joint};
        errorMap=eye(d)-method.projectors{r};
        Cq=model.C(:,:,i);den=sum((H*Cq).*H,'all');
        response_energy_loss=max(0,sum((H*errorMap*Cq).*(H*errorMap),'all')/den);
        for modeIndex=1:4
            useJoint=ismember(modeIndex,[2 4]);useAnchor=modeIndex>=3;
            packetForWire=packet;
            if ~useJoint
                packetForWire.joint.enabled=false;packetForWire.joint.roots(:)=0;
                packetForWire.joint.roots=zeros(0,6,numel(cfg.exponents));
                packetForWire.joint.budget=zeros(0,6,numel(cfg.exponents));
            end
            vars=struct('packet',packetForWire,'envelope',packetEnvelope);
            if useAnchor,vars.anchor_packet=apacket;end
            pkg=fatigue.measure_package(fullfile(scratch,'measured_payload.mat'),vars,false);
            enc=etime.transform_seconds+etime.axis_summary_seconds+useJoint*etime.joint_summary_seconds+useAnchor*atiming.encode_seconds;
            dec=out.prediction_seconds+out.common_numerical_seconds+out.axis_decision_seconds+useJoint*out.joint_decision_seconds+useAnchor*enhanced.decode_seconds;
            if k==d
                pkg=fullpkg;enc=0;dec=out.prediction_seconds;
            end
            anchorAgain=useAnchor*atiming.encode_seconds*(r>1 && k<d);
            prefixEncoder(modeIndex)=prefixEncoder(modeIndex)+enc-anchorAgain;
            prefixReceiver(modeIndex)=prefixReceiver(modeIndex)+dec;
            score=fatigue.score(out.predJ,bounds{modeIndex},full.J,cfg.nearcritical_tau);
            for mm=1:numel(cfg.exponents)
                row=common;row.method=method.name;row.summary=modeNames(modeIndex);row.rank=k;row.dimension=d;row.m=cfg.exponents(mm);
                a=score{mm};fn=fieldnames(a);for z=1:numel(fn),row.(fn{z})=a.(fn{z});end
                row.certified=bounds{modeIndex}.accepted(mm)&&k<d;
                row.actual_pass=a.field_error<=cfg.field_tolerance&&a.control_deficit<=cfg.control_tolerance;
                row.response_energy_loss=response_energy_loss;
                row.numeric_root_budget_relative_peak=out.numeric_budget_relative_to_pred_peak(mm);
                row.axis_to_joint_root_gain=max(out.axis.residual_root_bound(:,mm)-out.joint.residual_root_bound(:,mm))/max(max(full.roots(:,mm)),realmin);
                row.package_bytes=pkg.bytes;row.full_package_bytes=fullpkg.bytes;row.zip_package_bytes=zip_bytes;row.rf_field_package_bytes=fieldpkg.bytes;
                row.full_serialization_seconds=fullpkg.write_seconds;row.rf_field_serialization_seconds=fieldpkg.write_seconds;
                row.nullspace_package_bytes=nullBaseline.bytes;row.nullspace_payload_ratio=nullBaseline.bytes/fullpkg.bytes;
                row.nullspace_field_bound=nullBaseline.field_bound(mm);
                if k<d,row.public_basis_bytes=fit.public_basis_bytes(methodIndex);else,row.public_basis_bytes=0;end
                row.public_basis_amortized_bytes=row.public_basis_bytes/fit.test_record_count;
                row.payload_ratio=(pkg.bytes+row.public_basis_amortized_bytes)/fullpkg.bytes;
                row.encoder_seconds=enc;row.receiver_seconds=dec;row.serialization_seconds=pkg.write_seconds;
                row.sequential_encoder_seconds=prefixEncoder(modeIndex);row.sequential_receiver_seconds=prefixReceiver(modeIndex);
                row.full_reference_seconds=full.compute_seconds;row.full_zip_seconds=zip_seconds;
                rows{end+1}=row;
                if mm==1 && isempty(selected{methodIndex,modeIndex}) && (row.certified||k==d)
                    selected{methodIndex,modeIndex}=row;
                    fields{methodIndex,modeIndex}=struct('rank',k,'predJ',out.predJ,'lower',bounds{modeIndex}.lower, ...
                        'upper',bounds{modeIndex}.upper,'selected_index',bounds{modeIndex}.selected_index, ...
                        'inner',bounds{modeIndex}.inner,'outer',bounds{modeIndex}.outer);
                elseif mm==2 && isempty(selected_m5{methodIndex,modeIndex}) && (row.certified||k==d)
                    selected_m5{methodIndex,modeIndex}=row;
                end
            end
        end
    end
end
metrics=struct2table([rows{:}]);
assert(all(metrics.max_interval_violation<=cfg.verification_violation_tolerance_relative_peak), 'Interval verification failed');
assert(all(metrics.bound_violation<=cfg.verification_violation_tolerance_relative_peak), 'Decision bound verification failed');
assert(~any(metrics.set_violation),'Near-critical set verification failed');
result=struct('record_id',id,'cache_key',identity.cache_key,'cache_hit',false, ...
    'metrics',metrics,'selected',struct2table([selected{:}]), ...
    'selected_m5_reselected',struct2table([selected_m5{:}]),'selected_fields',{fields}, ...
    'anchor_indices',fit.anchors.indices,'actual_elapsed_seconds',toc(clock),'load_seconds',load_seconds, ...
    'full_reference_cache_hit',full.cache_hit,'source_sha256',record.record_sha256);
temporary=[destination '.tmp.mat'];save(temporary,'result','-v7');
movefile(temporary,destination,'f');
writetable(result.metrics,fullfile(casefolder,[id '_metrics.csv']));
writetable(result.selected,fullfile(casefolder,[id '_selected_m3.csv']));
writetable(result.selected_m5_reselected,fullfile(casefolder,[id '_selected_m5_reselected.csv']));
if isfolder(scratch),rmdir(scratch);end
end
