function [E,detail]=cert_joint_upper(A,rho,joint)
E=abs(A)*rho;axis=E;
if ~joint.enabled || isempty(joint.pairs)
    detail=struct('strictly_improved_entries',0,'pairs',0);return;
end
P=size(A,1);nm=size(rho,2);result=zeros(P,nm);used=false(1,size(A,2));
assert(isequal(joint.grid_angles,(0:7)*pi/8)&&isequal(joint.nonaxis_indices,[2 3 4 6 7 8]));
assert(isequal(joint.pairs,reshape(1:2*floor(size(A,2)/2),2,[])'));
assert(isequal(size(joint.roots),[floor(size(A,2)/2) 6 nm])&&isequal(size(joint.budget),size(joint.roots)));
assert(all(isfinite([joint.roots(:);joint.budget(:)]))&&all(joint.roots(:)>=0&joint.budget(:)>=0));
theta=joint.grid_angles;
for p=1:size(joint.pairs,1)
    ix=joint.pairs(p,:);used(ix)=true;a=A(:,ix);
    D=[cos(theta);sin(theta)];D(:,1)=[1;0];D(:,5)=[0;1];
    rr=zeros(8,nm);rr(1,:)=rho(ix(1),:);rr(5,:)=rho(ix(2),:);
    rr(joint.nonaxis_indices,:)=reshape(joint.roots(p,:,:)+joint.budget(p,:,:),6,nm);
    angle=mod(atan2(a(:,2),a(:,1)),pi);sector=min(8,floor(angle/(pi/8))+1);
    pairBound=abs(a)*rho(ix,:);
    for s=1:8
        ids=find(sector==s);if isempty(ids),continue;end
        s2=mod(s,8)+1;U=[D(:,s),D(:,s2)];if s==8,U(:,2)=-U(:,2);end
        c=a(ids,:)';flip=(c(2,:)<0)|(c(2,:)==0&c(1,:)<0);c(:,flip)=-c(:,flip);
        lam=U\c;
        resid=abs(c-U*lam)+cert_gamma(4)*(abs(c)+abs(U)*abs(lam));
        v=abs(lam)'*rr([s s2],:)+resid'*rho(ix,:);
        v=v*(1+cert_gamma(6));pairBound(ids,:)=min(pairBound(ids,:),v);
    end
    result=result+pairBound;
end
if any(~used),result=result+abs(A(:,~used))*rho(~used,:);end
E=min(axis,result*(1+cert_gamma(max(1,size(joint.pairs,1)+1))));
detail=struct('strictly_improved_entries',sum(E<axis,'all'),'pairs',size(joint.pairs,1));
end
