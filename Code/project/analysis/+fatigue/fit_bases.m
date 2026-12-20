function fit=fit_bases(M,C,H,train,cfg)
t=tic;d=size(H,2);groups=unique(M.group_id(train));Ct=zeros(d);
for g=groups'
    ix=find(train & M.group_id==g);Ct=Ct+mean(C(:,:,ix),3)/numel(groups);
end
Ct=(Ct+Ct')/2;stddev=sqrt(max(diag(Ct),0));
stddev=max(stddev,max(stddev)*1e-12);S=diag(stddev);
K=(Ct./stddev)./stddev';K=(K+K')/2;
[U,D]=eig(K);[lam,order]=sort(diag(D),'descend');U=U(:,order);
assert(min(lam)>-1e-9*max(lam),'Train covariance is not positive semidefinite');
floorvalue=max(lam)*cfg.covariance_eigenvalue_floor_relative;
L=U*diag(sqrt(max(lam,floorvalue)))*U';
[~,singular,V]=svd(H*S*L,0);bases={S*U,S*L*V};names=["PCA","response_POD"];
if d==6,ranks=cfg.single6_ranks(:)';else,ranks=cfg.multilevel54_ranks(:)';end
methods=cell(2,1);den=sum((H*Ct).*H,'all');
for a=1:2
    B=bases{a};
    for j=1:d,[~,p]=max(abs(B(:,j)));if B(p,j)<0,B(:,j)=-B(:,j);end,end
    scale=max(abs(B),[],2);inverse=(B./scale)\diag(1./scale);
    retained=zeros(1,numel(ranks));projectors=cell(1,numel(ranks));
    for r=1:numel(ranks)
        k=ranks(r);if k==d,P=eye(d);else,P=B(:,1:k)*inverse(1:k,:);end
        E=eye(d)-P;loss=sum((H*E*Ct).*(H*E),'all')/den;
        retained(r)=max(0,min(1,1-loss));projectors{r}=P;
    end
    methods{a}=struct('name',names(a),'B',B,'G',H*B,'ranks',ranks, ...
        'training_response_energy_retained',retained,'projectors',{projectors}, ...
        'basis_rcond_raw',rcond(B),'basis_rcond_row_scaled',rcond(B./scale));
end
fit=struct('Ctrain',Ct,'methods',{methods},'anchors',cert_select_anchors(H,Ct,cfg.anchors), ...
    'train_groups',numel(groups),'train_records',sum(train), ...
    'standardized_covariance_eigenvalues',lam,'regularization_floor',floorvalue, ...
    'regularized_eigenvalues',sum(lam<floorvalue), ...
    'response_singular_values',diag(singular),'seconds',toc(t));
end
