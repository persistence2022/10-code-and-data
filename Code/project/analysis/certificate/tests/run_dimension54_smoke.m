root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));
rng(20261019,'twister');started=tic;d=54;N=57;P=31;m=[3 5];
q=randn(N,d);[U,~]=qr(randn(d));B=U*diag(logspace(-2,2,d));
H=randn(P,d);training=randn(200,d);C=training'*training/200;
anc=cert_select_anchors(H,C,16);[ap,at]=cert_encode_anchors(q,H,anc,56,m);
truth=cert_rf_root(q*H',m).^m/56;rows=[];
for k=[8 16 53 54]
 [packet,enc]=cert_encode(q,B,k,struct('T',56,'m',m));
 dec=cert_decode(packet,struct('H',H,'B',B,'G',H*B));
 aa=cert_apply_anchors(packet,struct('H',H,'B',B,'G',H*B),dec,ap);
 gap=max(max(aa.joint.lower-truth,truth-aa.joint.upper),[],1)./max(truth,[],1);
 assert(all(gap<1e-10));
 rows=[rows;struct('rank',k,'max_violation_relative_peak',max(gap), ...
  'axis_payload_doubles',enc.axis_numeric_doubles,'joint_payload_doubles',enc.joint_additional_numeric_doubles, ...
  'anchor_bytes',at.numeric_payload_bytes,'encode_seconds',enc.total_seconds,'decode_seconds',dec.decode_seconds)];
end
result=struct('status','PASS_DIMENSION54_SMOKE','actual_matlab',version,'seed',20261019, ...
 'elapsed_seconds',toc(started),'dimension',d,'ranks',[8 16 53 54],'basis_rcond',rcond(B), ...
 'rows',rows,'scope','synthetic dimensional compatibility; not physical validation or formal population analysis');
fid=fopen(fullfile(root,'results','dimension54_smoke.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(result,'PrettyPrint',true));fclose(fid);disp(result);
