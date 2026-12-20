function report=run_energy_only_tests
here=fileparts(mfilename('fullpath'));stage=fileparts(here);addpath(here,fullfile(stage,'certificate','src'));
rng(20261018);cases=[6 2;6 5;54 8;54 53];rows=cell(4,1);
for j=1:4
 d=cases(j,1);k=cases(j,2);q=randn(37,d);if j==2,q=repmat(q(1,:),37,1);end
 [Q,~]=qr(randn(d));B=diag(logspace(-2,2,d))*Q;
 env=struct('record_id','synthetic_only','model_dimension',d,'duration_s',36);
 [s,p]=energy_only_measure(q,B,k,env,fullfile(here,'synthetic_wire.mat'));
 [reference,~]=cert_encode(q,B,k,struct('T',36,'m',[3 5],'joint',false));
 assert(isequaln(p.y,reference.y)&&s.bytes>numel(p.y)*8&&s.readback_verified);
 rows{j}=struct('dimension',d,'rank',k,'bytes',s.bytes,'retained_history_exactly_matches',true,'readback_verified',true);
end
report=struct('status','PASS_ENERGY_ONLY_TOY_WRITE_READ','actual_matlab',version,'formal_performance_read',false,'cases',{rows});
f=fopen(fullfile(here,'toy_validation.json'),'w','n','UTF-8');fprintf(f,'%s',jsonencode(report,'PrettyPrint',true));fclose(f);
disp(jsonencode(report,'PrettyPrint',true));
end
