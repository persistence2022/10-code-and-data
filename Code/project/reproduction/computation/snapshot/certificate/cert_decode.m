function out=cert_decode(packet,public,opts)
if nargin<3,opts=struct;end
if ~isfield(opts,'chunk_size'),opts.chunk_size=128;end
if ~isfield(opts,'numerical_budget'),opts.numerical_budget=true;end
t0=tic;
allowed={'version','y','rho','T','m','rank','dimension','samples','identity_fallback','joint','numeric'};
assert(all(ismember(fieldnames(packet),allowed)),'Unexpected packet field.');
allowedPublic={'H','B','G'};assert(all(ismember(fieldnames(public),allowedPublic)),'Unexpected public field.');
validateattributes(packet.y,{'double'},{'2d','real','finite','nonempty'});
validateattributes(packet.T,{'double'},{'scalar','positive','finite'});
y=packet.y;[N,k]=size(y);d=packet.dimension;m=packet.m;
assert(k==packet.rank&&N==packet.samples&&isequal(size(packet.rho),[d-k numel(m)]));
assert(all(packet.rho(:)>=0));
assert(isequal(size(packet.numeric.rho_budget),size(packet.rho)));
assert(isequal(size(packet.numeric.transform_roots),[d numel(m)]));
assert(all(isfinite([packet.rho(:);packet.numeric.rho_budget(:);packet.numeric.transform_roots(:)])));
assert(all(packet.numeric.rho_budget(:)>=0)&&all(packet.numeric.transform_roots(:)>=0));
H=public.H;assert(size(H,2)==d&&all(isfinite(H(:))));
if packet.identity_fallback
    assert(k==d);G=H;dG=zeros(size(G));
else
    B=public.B;assert(isequal(size(B),[d d]));
    if isfield(public,'G'),G=public.G;else,G=H*B;end
    assert(isequal(size(G),size(H))&&all(isfinite(G(:))));
    refG=H*B;declared=abs(G-refG);
    dG=declared+cert_gamma(d)*(abs(H)*abs(B));
end
np=size(H,1);nm=numel(m);tr=tic;predRoot=zeros(np,nm);rfBudget=predRoot;
for first=1:opts.chunk_size:np
    ids=first:min(first+opts.chunk_size-1,np);
    if all(all(y==y(1,:))),x=zeros(N,numel(ids));else,x=y*G(ids,1:k)';end
    [predRoot(ids,:),rfBudget(ids,:)]=cert_rf_root(x,m);
end
predictSeconds=toc(tr);tc=tic;rho=packet.rho;numeric=zeros(np,nm);predictionNumeric=numeric;
if opts.numerical_budget
    rho=rho+packet.numeric.rho_budget;
    [retainedR,retainedBudget]=cert_rf_root(y,m);
    allR=[retainedR+retainedBudget;rho];
    numeric=abs(H)*packet.numeric.transform_roots+dG*allR;
    dotLinf=cert_gamma(k)*(abs(G(:,1:k))*max(abs(y),[],1)');
    if all(all(y==y(1,:))),dotLinf(:)=0;end
    predictionNumeric=rfBudget+cert_linf_root_bound(dotLinf,N,m);
else
    packet.joint.budget(:)=0;
end
predJ=predRoot.^m/packet.T;commonNumericalSeconds=toc(tc);ta=tic;
Eaxis=abs(G(:,k+1:d))*rho;
if opts.numerical_budget
    propagation=cert_gamma(max(1,d-k))*(Eaxis+numeric+predictionNumeric);
    numerical= numeric+predictionNumeric+propagation;
else,numerical=zeros(np,nm);end
axis=makebounds(predRoot,Eaxis,numerical,packet.T,m,predJ,opts);
axisDecisionSeconds=toc(ta);tj=tic;
[Ejoint,jointDetail]=cert_joint_upper(G(:,k+1:d),rho,packet.joint);
joint=makebounds(predRoot,Ejoint,numerical,packet.T,m,predJ,opts);
jointDecisionSeconds=toc(tj);
axis.residual_root_bound=Eaxis;joint.residual_root_bound=Ejoint;
out=struct('version','residual_cycle_schema    ','m',m,'predRoot',predRoot,'predJ',predJ, ...
    'axis',axis,'joint',joint,'numerical_root_budget',numerical, ...
    'numeric_budget_relative_to_pred_peak',max(numerical,[],1)./max(max(predRoot,[],1),realmin), ...
    'joint_detail',jointDetail,'prediction_seconds',predictSeconds,'decode_seconds',toc(t0), ...
    'common_numerical_seconds',commonNumericalSeconds,'axis_decision_seconds',axisDecisionSeconds, ...
    'joint_decision_seconds',jointDecisionSeconds, ...
    'input_information','retained histories, residual roots, numerical metadata, shared H/B/G', ...
    'formal_directed_rounding_certificate',false);
end
function b=makebounds(R,E,num,T,m,pred,opts)
total=E+num;lo=max(0,R-total).^m/T;hi=(R+total).^m/T;
if opts.numerical_budget
    lo=lo*(1-32*eps);hi=hi*(1+32*eps);
end
assert(all(isfinite([lo(:);hi(:);pred(:)])),'Demand outside representable range.');
b=cert_box_decisions(pred,lo,hi,opts);
end
