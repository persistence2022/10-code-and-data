root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));
outdir=fullfile(root,'results','wirecheck');if ~isfolder(outdir),mkdir(outdir);end
started=tic;rng(20261020,'twister');rows={};
for d=[6 54]
 N=73;P=37;m=[3 5];q=randn(N,d);H=randn(P,d);
 train=randn(150,d);C=train'*train/150;[U,~]=qr(randn(d));B=U*diag(logspace(-1,1,d));
 anchors=cert_select_anchors(H,C,16);anchor_packet=cert_encode_anchors(q,H,anchors,72,m);
 public=struct('H',H,'B',B,'G',H*B);
 basisHash=hashbytes(typecast(B(:),'uint8'));hHash=hashbytes(typecast(H(:),'uint8'));
 public_metadata=struct('model_id',sprintf('synthetic_d%d',d),'fold_id','synthetic_train_only', ...
  'basis_method','fixed_random_orthogonal_scaled','basis_sha256',basisHash,'H_sha256',hHash, ...
  'dimension',d,'points',P,'version','wire_check_schema');
 if d==6,ranks=[2 5];else,ranks=[8 53];end
 for k=ranks
  casePath=fullfile(outdir,sprintf('d%d_k%d',d,k));if ~isfolder(casePath),mkdir(casePath);end
  [fullPacket,~]=cert_encode(q,B,k,struct('T',72,'m',m));
  reference=cert_decode(fullPacket,public);referenceAnchor=cert_apply_anchors(fullPacket,public,reference,anchor_packet);
  packet=fullPacket;packet.joint.enabled=false;
  packet.joint.roots=zeros(0,6,numel(m));packet.joint.budget=zeros(0,6,numel(m));
  envelope=struct('record_id',sprintf('synthetic_d%d_k%d',d,k), ...
   'model_id',public_metadata.model_id,'fold_id',public_metadata.fold_id, ...
   'basis_method',public_metadata.basis_method,'basis_sha256',basisHash,'H_sha256',hHash, ...
   'samples',N,'dimension',d,'duration_s',72,'target_exponents',m, ...
   'stress_units','synthetic dimensionless benchmark','boundary_rule','all half cycles retained');
  save(fullfile(casePath,'public.mat'),'public','public_metadata','-v6');
  save(fullfile(casePath,'axis.mat'),'packet','envelope','-v6');
  save(fullfile(casePath,'axis_anchor16.mat'),'packet','envelope','anchor_packet','-v6');
  W=load(fullfile(casePath,'axis.mat'));A=load(fullfile(casePath,'axis_anchor16.mat'));
  shared=load(fullfile(casePath,'public.mat'));
  assert(isempty(W.packet.joint.roots)&&isempty(W.packet.joint.budget)&&~W.packet.joint.enabled);
  assert(strcmp(W.envelope.basis_sha256,shared.public_metadata.basis_sha256));
  assert(strcmp(W.envelope.H_sha256,shared.public_metadata.H_sha256));
  assert(strcmp(hashbytes(typecast(shared.public.B(:),'uint8')),W.envelope.basis_sha256));
  assert(strcmp(hashbytes(typecast(shared.public.H(:),'uint8')),W.envelope.H_sha256));
  received=cert_decode(W.packet,shared.public);
  receivedAnchor=cert_apply_anchors(A.packet,shared.public,received,A.anchor_packet);
  assert(isequaln(received.predJ,reference.predJ));
  assert(isequaln(received.axis,reference.axis));
  assert(isequaln(received.numerical_root_budget,reference.numerical_root_budget));
  assert(isequaln(receivedAnchor.axis,referenceAnchor.axis));
  zz=dir(fullfile(casePath,'axis.mat'));aa=dir(fullfile(casePath,'axis_anchor16.mat'));
  pp=dir(fullfile(casePath,'public.mat'));
  rows{end+1}=struct('dimension',d,'rank',k,'axis_exact_equal',true, ...
   'axis_anchor16_exact_equal',true,'joint_numeric_values_on_wire',numel(W.packet.joint.roots)+numel(W.packet.joint.budget), ...
   'axis_mat_schema_bytes',zz.bytes,'axis_anchor_mat_schema_bytes',aa.bytes,'shared_public_mat_schema_bytes',pp.bytes, ...
   'basis_hash_verified',true,'H_hash_verified',true);
 end
end
result=struct('status','PASS_SERIALIZED_AXIS_RECEIVER_ISOLATION','actual_matlab',version, ...
 'seed',20261020,'elapsed_seconds',toc(started),'cases',struct2table([rows{:}]), ...
 'coverage','synthetic 6 and 54 dimensions; actual MAT v6 save/read; axis and axis+anchor16', ...
 'frozen_source_modified',false);
result.cases=table2struct(result.cases);
fid=fopen(fullfile(root,'results','axis_wire_isolation.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(result,'PrettyPrint',true));fclose(fid);disp(result);
function h=hashbytes(b)
 md=java.security.MessageDigest.getInstance('SHA-256');md.update(b);
 v=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(v,2).',1,[]));
end
