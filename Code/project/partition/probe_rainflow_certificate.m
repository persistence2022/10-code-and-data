out=fileparts(mfilename('fullpath'));
rng(20261017,'twister');
exponents=[1 2 3 5];
r=struct('status','RUNNING','seed',20261017,'triangle_checks',0, ...
    'field_interval_checks',0,'set_inclusion_checks',0, ...
    'triangle_violations',0,'field_interval_violations',0, ...
    'set_inclusion_violations',0,'max_normalized_triangle_excess',0, ...
    'max_normalized_interval_excess',0);
started=tic;
for trial=1:300
    n=17+mod(trial,32);
    x=randn(n,1); y=randn(n,1);
    if mod(trial,3)==0, x=cumsum(x); end
    if mod(trial,5)==0, y=round(y); end
    if mod(trial,7)==0, x=linspace(-1,1,n)'; end
    if mod(trial,11)==0, y=ones(n,1); end
    for m=exponents
        a=rfroot(x+y,m); b=rfroot(x,m)+rfroot(y,m);
        excess=(a-b)/max([1 a b]);
        r.triangle_checks=r.triangle_checks+1;
        r.triangle_violations=r.triangle_violations+(excess>1e-10);
        r.max_normalized_triangle_excess=max(r.max_normalized_triangle_excess,excess);
    end
end
for trial=1:30
    q=randn(73,6); H=randn(24,6); [V,~]=qr(randn(6));
    k=1+mod(trial-1,6); U=V(:,1:k); W=V(:,k+1:end);
    shat=q*(U*U')*H'; s=q*H'; z=q*W; A=H*W;
    for m=exponents
        rh=columnroots(shat,m); rf=columnroots(s,m);
        rz=columnroots(z,m); E=abs(A)*rz;
        L=max(0,rh-E).^m; B=(rh+E).^m; J=rf.^m;
        excess=max(L-J,J-B)./max(1,J);
        r.field_interval_checks=r.field_interval_checks+numel(J);
        r.field_interval_violations=r.field_interval_violations+sum(excess>1e-10);
        r.max_normalized_interval_excess=max(r.max_normalized_interval_excess,max(excess));
        for tau=[0 .01 .05 .1]
            tol=1e-10*max(1,max(J));
            C=J>=(1-tau)*max(J)-tol;
            I=L>=(1-tau)*max(B)+tol;
            O=B>=(1-tau)*max(L)-tol;
            r.set_inclusion_checks=r.set_inclusion_checks+1;
            r.set_inclusion_violations=r.set_inclusion_violations+any(I & ~C)+any(C & ~O);
        end
    end
end
r.elapsed_seconds=toc(started);
r.actual_matlab_version=version;
r.rainflow_function=which('rainflow');
r.tolerance_normalized=1e-10;
r.scope='Synthetic finite-sample implementation probes only. Not a proof, performance benchmark, full dataset run, or physical validation.';
r.residual_convention='MATLAB rainflow Count column retained, including Count=0.5; Range column is full range.';
assert(r.triangle_violations==0 && r.field_interval_violations==0 && r.set_inclusion_violations==0,'partition:Violation','A candidate mathematical condition failed.');
r.status='PASS_BOUNDED_PROBE';
fid=fopen(fullfile(out,'certificate_probe_results.json'),'w','n','UTF-8');
fprintf(fid,'%s',jsonencode(r,'PrettyPrint',true));fclose(fid);
disp(r);
function y=rfroot(x,m)
    if isempty(x)||all(x==x(1)), y=0; return; end
    c=rainflow(x);
    y=sum(c(:,1).*c(:,2).^m)^(1/m);
end
function y=columnroots(X,m)
    y=zeros(size(X,2),1);
    for j=1:size(X,2), y(j)=rfroot(X(:,j),m); end
end
