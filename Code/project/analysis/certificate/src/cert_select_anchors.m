function anchors=cert_select_anchors(H,C,nAnchors)
if nargin<3,nAnchors=16;end
d=size(H,2);P=size(H,1);
validateattributes(H,{'double'},{'2d','real','finite','nonempty'});
validateattributes(C,{'double'},{'size',[d d],'real','finite'});
validateattributes(nAnchors,{'double'},{'scalar','integer','positive','<=',P});
C=(C+C')/2;[V,L]=eig(C);lam=diag(L);
tol=64*eps*max(norm(C,2),realmin);
assert(min(lam)>=-tol,'Training covariance is not positive semidefinite.');
A=H*V*diag(sqrt(max(lam,0)));norm2=sum(A.^2,2);
[~,first]=max(norm2);indices=zeros(nAnchors,1);indices(1)=first;
distance=inf(P,1);selected=false(P,1);scores=zeros(nAnchors,1);
scores(1)=sqrt(norm2(first));
for j=1:nAnchors
    a=indices(j);selected(a)=true;
    newdistance=min(sum((A-A(a,:)).^2,2),sum((A+A(a,:)).^2,2));
    distance=min(distance,newdistance);distance(selected)=-inf;
    if j<nAnchors,[v,ix]=max(distance);indices(j+1)=ix;scores(j+1)=sqrt(max(v,0));end
end
anchors=struct('version','anchor_information    ','indices',indices, ...
    'algorithm','training_RMS_projective_farthest_point','requested_count',nAnchors, ...
    'selection_scores',scores,'training_rms',sqrt(norm2(indices)), ...
    'test_information_used',false,'covariance_eigenvalues',lam);
end
