function [packet,timing]=cert_encode(q,B,k,opts)
t0=tic;if ~isfield(opts,'m'),opts.m=[3 5];end
if ~isfield(opts,'joint'),opts.joint=true;end
validateattributes(q,{'double'},{'2d','real','finite','nonempty'});
[N,d]=size(q);validateattributes(B,{'double'},{'size',[d d],'real','finite'});
validateattributes(k,{'double'},{'scalar','integer','>=',1,'<=',d});
validateattributes(opts.T,{'double'},{'scalar','real','finite','positive'});
m=opts.m;identity=(k==d);
if identity
    Y=q;transformRoots=zeros(d,numel(m));transformRound=zeros(d,numel(m));
    rawRcond=1;scaledRcond=1;
else
    rowScale=max(abs(B),[],2);assert(all(rowScale>0),'Zero row in basis.');
    scaledB=B./rowScale;rawRcond=rcond(B);scaledRcond=rcond(scaledB);
    assert(scaledRcond>1e-14,'Row-scaled basis fails the fixed conditioning threshold.');
    Y=(scaledB\(q'./rowScale))';assert(all(isfinite(Y),'all'));
    reconstructed=Y*B';e=q-reconstructed;
    [transformRoots,eb]=cert_rf_root(e,m);
    linf=cert_gamma(d)*(abs(B)*max(abs(Y),[],1)') ...
        +eps*(max(abs(q),[],1)'+max(abs(reconstructed),[],1)');
    transformRound=eb+cert_linf_root_bound(linf,N,m);
    transformRoots=transformRoots+transformRound;
    if all(all(q==q(1,:)))
        transformRoots(:)=0;transformRound(:)=0;
        Y=repmat(Y(1,:),N,1);
    end
end
transformSeconds=toc(t0);tr=tic;
if k<d,[rho,rhoBudget]=cert_rf_root(Y(:,k+1:d),m);else,rho=zeros(0,numel(m));rhoBudget=rho;end
axisSummarySeconds=toc(tr);tj=tic;
joint=struct('enabled',logical(opts.joint),'grid_angles',(0:7)*pi/8, ...
    'nonaxis_indices',[2 3 4 6 7 8],'pairs',reshape(1:2*floor((d-k)/2),2,[])', ...
    'roots',zeros(floor((d-k)/2),6,numel(m)), ...
    'budget',zeros(floor((d-k)/2),6,numel(m)));
if opts.joint
    for p=1:size(joint.pairs,1)
        z=Y(:,k+joint.pairs(p,:));theta=joint.grid_angles(joint.nonaxis_indices);
        U=[cos(theta);sin(theta)];w=z*U;
        [r,b]=cert_rf_root(w,m);
        linf=cert_gamma(2)*(abs(U)'*max(abs(z),[],1)');
        b=b+cert_linf_root_bound(linf,N,m);
        joint.roots(p,:,:)=reshape(r,[1 6 numel(m)]);
        joint.budget(p,:,:)=reshape(b,[1 6 numel(m)]);
    end
end
jointSummarySeconds=toc(tj);
packet=struct('version','residual_cycle_schema    ','y',Y(:,1:k), ...
    'rho',rho,'T',opts.T,'m',m,'rank',k,'dimension',d,'samples',N, ...
    'identity_fallback',identity,'joint',joint, ...
    'numeric',struct('rho_budget',rhoBudget,'transform_roots',transformRoots, ...
    'transform_round_allowance',transformRound, ...
    'basis_rcond_raw',rawRcond,'basis_rcond_row_scaled',scaledRcond, ...
    'scheme','engineering_forward_bounds_plus_64epsN_rainflow', ...
    'formal_directed_rounding_certificate',false));
axisCount=numel(packet.y)+numel(packet.rho)+numel(packet.numeric.rho_budget) ...
    +numel(packet.numeric.transform_roots)+numel(packet.numeric.transform_round_allowance)+2;
jointCount=0;if opts.joint,jointCount=numel(joint.roots)+numel(joint.budget);end
timing=struct('transform_seconds',transformSeconds,'summary_seconds',axisSummarySeconds+jointSummarySeconds, ...
    'axis_summary_seconds',axisSummarySeconds,'joint_summary_seconds',jointSummarySeconds, ...
    'total_seconds',toc(t0),'axis_numeric_doubles',axisCount, ...
    'joint_additional_numeric_doubles',jointCount, ...
    'scope','numeric fields only; MAT container and shared metadata counted separately');
end
