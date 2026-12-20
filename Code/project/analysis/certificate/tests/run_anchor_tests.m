root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));
outdir=fullfile(root,'results');rng(20261018,'twister');started=tic;m=[3 5];
viol=0;setviol=0;decviol=0;nonmonotone=0;checks=0;bytes=[];
for trial=1:20
 P=31;d=6;N=47+trial;H=randn(P,d);training=randn(100,d)*diag(1:6);
 C=training'*training/100;anchors=cert_select_anchors(H,C,16);
 assert(isequal(anchors,cert_select_anchors(H,C,16)));assert(numel(unique(anchors.indices))==16);
 Q=randn(N,d);[B,~]=qr(randn(d));
 if trial==1,Q(:)=0;end
 if trial==2,Q(:)=4;end
 if trial==3,Q=Q*1e-15;end
 [ap,tm]=cert_encode_anchors(Q,H,anchors,double(N-1),m);bytes(end+1)=tm.numeric_payload_bytes;
 if all(Q==Q(1,:),'all'),truth=zeros(P,2);else,truth=cert_rf_root(Q*H',m).^m/(N-1);end
 for k=1:6
  pk=cert_encode(Q,B,k,struct('T',double(N-1),'m',m));pub=struct('H',H,'B',B,'G',H*B);
  dec=cert_decode(pk,pub);en=cert_apply_anchors(pk,pub,dec,ap);
  for method=["axis","joint"]
   b=en.(method);base=dec.(method);peak=max(truth,[],1);scale=max(peak,realmin);
   viol=viol+sum(max(max(b.lower-truth,truth-b.upper),[],1)./scale>1e-10);
   tru=truth>=.95*peak;setviol=setviol+any(b.inner&~tru,'all')+any(tru&~b.outer,'all');
   nonmonotone=nonmonotone+sum(b.lower<base.lower,'all')+sum(b.upper>base.upper,'all');
   for mm=1:2
    if peak(mm)==0,af=0;ac=0;else
      af=max(abs(dec.predJ(:,mm)-truth(:,mm)))/peak(mm);ac=1-truth(b.selected_index(mm),mm)/peak(mm);
    end
    decviol=decviol+(af>b.field_bound(mm)+1e-10)+(ac>b.control_bound(mm)+1e-10);
   end
   checks=checks+P*2;
  end
 end
end
assert(viol==0&&setviol==0&&decviol==0&&nonmonotone==0);assert(all(bytes==576));
maxgap=0;
for t=1:100
 lo=rand(4,1);hi=lo+rand(4,1);pred=3*rand(4,1);
 b=cert_box_decisions_general(pred,lo,hi);mf=0;mc=0;
 for bits=0:15
  v=lo+(hi-lo).*bitget(bits,1:4)';M=max(v);
  mf=max(mf,max(abs(pred-v))/M);mc=max(mc,1-v(b.selected_index)/M);
 end
 maxgap=max(maxgap,max(abs([mf-b.field_bound,mc-b.control_bound])));
end
assert(maxgap<1e-12);
a=[0;1;0;-1;0];Q=[a a];H=[1 1;1 -1];B=eye(2);
anchors=cert_select_anchors(H,eye(2),2);ap=cert_encode_anchors(Q,H,anchors,4,m);
pk=cert_encode(Q,B,1,struct('T',4,'m',m));pub=struct('H',H,'B',B,'G',H);
dec=cert_decode(pk,pub);en=cert_apply_anchors(pk,pub,dec,ap);
assert(isequal(dec.axis.residual_root_bound,dec.joint.residual_root_bound));
assert(all(en.joint.upper(2,:)<1e-20*dec.joint.upper(2,:)));
result=struct('status','PASS_FIXED_ANCHOR_EXTENSION','actual_matlab',version, ...
 'seed',20261018,'elapsed_seconds',toc(started),'anchor_count',16, ...
 'packets',120,'point_exponent_interval_checks',checks,'interval_violations',viol, ...
 'set_violations',setviol,'decision_violations',decviol,'widened_intersections',nonmonotone, ...
 'numeric_payload_increment_bytes',unique(bytes),'general_box_endpoint_checks',1600, ...
 'general_box_max_gap',maxgap,'single_residual_phase_mechanism_pass',true, ...
 'formal_directed_rounding_certificate',false,'coverage','synthetic key modules; no formal project result');
fid=fopen(fullfile(outdir,'anchor_key_module_tests.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(result,'PrettyPrint',true));fclose(fid);disp(result);
