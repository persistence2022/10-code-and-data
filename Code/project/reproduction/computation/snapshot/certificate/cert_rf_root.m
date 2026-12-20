function [R,budget,info] = cert_rf_root(X,m)
if nargin<2,m=[3 5];end
validateattributes(X,{'double'},{'2d','real','finite','nonempty'});
validateattributes(m,{'double'},{'row','real','finite','>=',1});
N=size(X,1);R=zeros(size(X,2),numel(m));counts=zeros(size(X,2),2);
for j=1:size(X,2)
    if all(X(:,j)==X(1,j)),continue;end
    if N==2
        R(j,:)=abs(X(2,j)-X(1,j))*.5.^(1./m);counts(j,1)=1;continue;
    end
    c=rainflow(X(:,j));
    assert(all(c(:,1)==0.5|c(:,1)==1),'Unexpected rainflow cycle weight.');
    a=max(c(:,2));
    if a==0,continue;end
    for mm=1:numel(m)
        R(j,mm)=a*sum(c(:,1).*(c(:,2)/a).^m(mm))^(1/m(mm));
    end
    counts(j,:)=[sum(c(:,1)==0.5),sum(c(:,1)==1)];
end
rel=64*eps*max(N,1);assert(rel<1e-3,'Record too long for this error model.');
budget=rel*R;
info=struct('samples',N,'half_cycles',counts(:,1),'full_cycles',counts(:,2), ...
    'relative_engineering_allowance',rel,'all_residual_half_cycles_retained',true, ...
    'formal_directed_rounding_certificate',false);
end
