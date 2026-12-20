function [s,timing]=cert_prepare_source_exact(q,B,opts,ranks)
t=tic;validateattributes(q,{'double'},{'2d','real','finite','nonempty'});
[N,d]=size(q);validateattributes(B,{'double'},{'size',[d d],'real','finite'});
validateattributes(opts.T,{'double'},{'scalar','real','finite','positive'});
if ~isfield(opts,'m'),opts.m=[3 5];end
if ~isfield(opts,'joint'),opts.joint=true;end
validateattributes(ranks,{'double'},{'row','integer','>=',1,'<=',d});
m=opts.m;
if all(ranks==d)
    s=struct('q',q,'Y',q,'T',opts.T,'m',m,'joint_enabled',logical(opts.joint), ...
        'ranks',ranks,'samples',N,'dimension',d,'transformRoots',zeros(d,numel(m)), ...
        'transformRound',zeros(d,numel(m)),'rawRcond',1,'scaledRcond',1, ...
        'axisRoots',zeros(d,numel(m)),'axisBudget',zeros(d,numel(m)), ...
        'pairStarts',[],'jointRoots',zeros(d-1,6,numel(m)),'jointBudget',zeros(d-1,6,numel(m)));
    timing=struct('transform_seconds',0,'axis_seconds',0,'joint_seconds',0, ...
        'unique_joint_pairs',0,'preparation_seconds',toc(t));return
end
rowScale=max(abs(B),[],2);assert(all(rowScale>0));
scaledB=B./rowScale;rawRcond=rcond(B);scaledRcond=rcond(scaledB);
assert(scaledRcond>1e-14);
Y=(scaledB\(q'./rowScale))';assert(all(isfinite(Y),'all'));
reconstructed=Y*B';e=q-reconstructed;
[transformRoots,eb]=cert_rf_root(e,m);
linf=cert_gamma(d)*(abs(B)*max(abs(Y),[],1)') ...
    +eps*(max(abs(q),[],1)'+max(abs(reconstructed),[],1)');
transformRound=eb+cert_linf_root_bound(linf,N,m);
transformRoots=transformRoots+transformRound;
if all(all(q==q(1,:)))
    transformRoots(:)=0;transformRound(:)=0;Y=repmat(Y(1,:),N,1);
end
transformSeconds=toc(t);t=tic;
[axisRoots,axisBudget]=cert_rf_root(Y,m);
axisSeconds=toc(t);t=tic;
pairStarts=[];
if opts.joint
    for k=ranks(ranks<d),pairStarts=union(pairStarts,k+1:2:d-1);end
end
jointRoots=zeros(d-1,6,numel(m));jointBudget=jointRoots;
theta=(0:7)*pi/8;nonaxis=[2 3 4 6 7 8];U=[cos(theta(nonaxis));sin(theta(nonaxis))];
for a=pairStarts(:)'
    z=Y(:,a:a+1);w=z*U;[r,b]=cert_rf_root(w,m);
    linf=cert_gamma(2)*(abs(U)'*max(abs(z),[],1)');
    b=b+cert_linf_root_bound(linf,N,m);
    jointRoots(a,:,:)=reshape(r,[1 6 numel(m)]);
    jointBudget(a,:,:)=reshape(b,[1 6 numel(m)]);
end
s=struct('q',q,'Y',Y,'T',opts.T,'m',m,'joint_enabled',logical(opts.joint), ...
    'ranks',ranks,'samples',N,'dimension',d,'transformRoots',transformRoots, ...
    'transformRound',transformRound,'rawRcond',rawRcond,'scaledRcond',scaledRcond, ...
    'axisRoots',axisRoots,'axisBudget',axisBudget,'pairStarts',pairStarts, ...
    'jointRoots',jointRoots,'jointBudget',jointBudget);
timing=struct('transform_seconds',transformSeconds,'axis_seconds',axisSeconds, ...
    'joint_seconds',toc(t),'unique_joint_pairs',numel(pairStarts), ...
    'preparation_seconds',transformSeconds+axisSeconds+toc(t));
end
