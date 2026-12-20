root=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(root,'src'));
outdir=fullfile(root,'results');if ~exist(outdir,'dir'),mkdir(outdir);end
started=tic;rng(20261017,'twister');m=[3 5];checks=struct;maxgap=-inf;
x=[0 3 3 4 4]';z=[0 0 -2 -2 -4]';
R=cert_rf_root([x z x+z],m);assert(max(abs(R(:,1).^3-[32;32;28]))<1e-10);
assert(all(cert_rf_root(ones(9,2)*7,m)==0,'all'));
assert(max(abs(cert_rf_root(x,m)-cert_rf_root(x+100,m)))<1e-12);
monotonic=cert_rf_root([0;4],m);assert(max(abs(monotonic-4*.5.^(1./m)))<1e-12);
checks.half_cycle_and_constant=true;
xx=zeros(100,5);rr=zeros(100,2);
for j=1:100,xx(j,:)=randi([-3 3],1,5);rr(j,:)=cert_rf_root(xx(j,:)',m);end
writematrix([xx rr],fullfile(outdir,'matlab_integer_rf_reference.csv'));
checks.independent_integer_reference_cases=100;
violation=0;setViolation=0;decisionViolation=0;jointViolation=0;numericLargest=0;
numericCases=0;zeroCases=0;count=0;fullCases=0;
for trial=1:30
 N=31+2*trial;d=6;P=17;Q=randn(N,d);H=randn(P,d);
 [U,~]=qr(randn(d));B=U*diag(logspace(-1,1,d));
 if trial==1,Q(:)=0;zeroCases=zeroCases+1;end
 if trial==2,Q(:)=2;zeroCases=zeroCases+1;end
 if trial==3,Q=Q*1e-15;end
 if trial==4,Q=Q+1e8;end
 if all(Q==Q(1,:),'all'),truthRoot=zeros(P,2);else,truthRoot=cert_rf_root(Q*H',m);end
 truth=truthRoot.^m/(N-1);
 for k=1:d
  [packet,~]=cert_encode(Q,B,k,struct('T',double(N-1),'m',m,'joint',true));
  dec=cert_decode(packet,struct('H',H,'B',B,'G',H*B));
  for method=["axis","joint"]
   b=dec.(method);peak=max(truth,[],1);sc=max(peak,realmin);
   gap=max(max(b.lower-truth,truth-b.upper),[],1)./sc;
   violation=violation+sum(gap>1e-10);maxgap=max(maxgap,max(gap));
   tru=truth>=(1-.05)*peak;
   setViolation=setViolation+any(b.inner&~tru,'all')+any(tru&~b.outer,'all');
   for mm=1:2
    if peak(mm)==0,af=0;ac=0;else
      af=max(abs(dec.predJ(:,mm)-truth(:,mm)))/peak(mm);
      ac=1-truth(b.selected_index(mm),mm)/peak(mm);
    end
    decisionViolation=decisionViolation+(af>b.field_bound(mm)+1e-10)+(ac>b.control_bound(mm)+1e-10);
   end
  end
  jointViolation=jointViolation+sum(dec.joint.residual_root_bound>dec.axis.residual_root_bound*(1+1e-12),'all');
  if k<d
   if all(Q==Q(1,:),'all'),ER=zeros(P,2);oracleBudget=ER;else
    Y=(B\Q')';GG=H*B(:,k+1:d);[ER,oracleBudget]=cert_rf_root(Y(:,k+1:d)*GG',m);
    oracleLinf=cert_gamma(d-k)*abs(GG)*max(abs(Y(:,k+1:d)),[],1)';
    oracleBudget=oracleBudget+cert_linf_root_bound(oracleLinf,N,m);
   end
   jointViolation=jointViolation+sum(ER>dec.joint.residual_root_bound+oracleBudget+1e-9*max(ER,[],1),'all');
  else
   assert(isequal(packet.y,Q));fullCases=fullCases+1;
  end
  if all(Q==Q(1,:),'all'),assert(all(dec.predJ==0,'all'));end
  numericLargest=max(numericLargest,max(dec.numeric_budget_relative_to_pred_peak));
  numericCases=numericCases+1;count=count+P*2*2;
 end
end
fprintf('PRECHECK interval=%d set=%d decision=%d joint=%d maxgap=%.17g\n',violation,setViolation,decisionViolation,jointViolation,maxgap);
assert(violation==0&&setViolation==0&&decisionViolation==0&&jointViolation==0);
checks.interval_point_exponent_bounds=count;checks.interval_violations=violation;
checks.nearcritical_set_violations=setViolation;checks.decision_violations=decisionViolation;
checks.joint_bound_violations=jointViolation;checks.identity_fallback_cases=fullCases;
checks.max_interval_violation_relative_peak=maxgap;
checks.max_numeric_root_allowance_relative_peak=numericLargest;
a=[0;1;0;-1;0];B=eye(2);H=[1 1;1 -1];
p1=cert_encode([a a],B,1,struct('T',4,'m',m));
p2=cert_encode([a -a],B,1,struct('T',4,'m',m));
assert(isequal(p1.y,p2.y)&&isequal(p1.rho,p2.rho));
f1=cert_rf_root([a a]*H',m).^m/4;f2=cert_rf_root([a -a]*H',m).^m/4;
assert(all(f1(2,:)==0)&&all(f2(1,:)==0)&&all(f1(1,:)>0)&&all(f2(2,:)>0));
checks.phase_counterexample=true;
boxgap=0;
for t=1:100
 lo=rand(4,1);hi=lo+rand(4,1);pred=lo+rand(4,1).*(hi-lo);
 b=cert_box_decisions(pred,lo,hi);maxF=0;maxC=0;
 for bits=0:15
  v=lo+(hi-lo).*bitget(bits,1:4)';M=max(v);
  maxF=max(maxF,max(abs(pred-v))/M);maxC=max(maxC,1-v(b.selected_index)/M);
 end
 boxgap=max(boxgap,max(abs([maxF-b.field_bound,maxC-b.control_bound])));
end
assert(boxgap<1e-12);checks.box_endpoint_cases=1600;checks.max_box_exactness_gap=boxgap;
b=cert_box_decisions([2;2],[2;2],[2;2]);assert(b.field_bound==0&&b.control_bound==0&&~b.unique_controller);
b=cert_box_decisions(zeros(3,1),zeros(3,1),zeros(3,1));assert(b.field_bound==0&&b.control_bound==0&&all(b.inner)&&all(b.outer));
b=cert_box_decisions(zeros(3,1),zeros(3,1),ones(3,1));assert(b.field_bound==1);
checks.zero_and_tied_decisions=true;
bad=p1;bad.FULL=f1;rejected=false;
try,cert_decode(bad,struct('H',H,'B',B));catch,rejected=true;end
assert(rejected);checks.full_field_rejection=true;
y=zeros(31,1);z=sin((0:30)'*.7);Q=[y z z];H=[0 1 -1;0 1 1];
p=cert_encode(Q,eye(3),1,struct('T',30,'m',m));b=cert_decode(p,struct('H',H,'B',eye(3)));
assert(all(b.joint.residual_root_bound(1,:)<1e-10*b.axis.residual_root_bound(1,:)));
checks.joint_cancellation_ratio=b.joint.residual_root_bound(1,:)./b.axis.residual_root_bound(1,:);
result=struct('status','PASS_KEY_MODULES','actual_matlab',version,'target','R2024b', ...
 'seed',20261017,'elapsed_seconds',toc(started),'checks',checks, ...
 'floating_point_status','conservative engineering allowances; no directed-rounding proof', ...
 'coverage','synthetic modules only; no formal project population results');
fid=fopen(fullfile(outdir,'certificate_key_module_tests.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(result,'PrettyPrint',true));fclose(fid);disp(result);
