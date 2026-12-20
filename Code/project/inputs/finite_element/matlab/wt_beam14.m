function [K, M, G, R, L] = wt_beam14(x1, x2, localY, sec)
x = x2(:)-x1(:); L = norm(x);
assert(L>1e-12, 'WT:ZeroLength', 'Beam length is zero.');
x = x/L; y = localY(:)-x*dot(x,localY(:));
assert(norm(y)>1e-10, 'WT:Axis', 'local_y is parallel to beam axis.');
y = y/norm(y); z = cross(x,y); z = z/norm(z);
R = [x.';y.';z.'];
K = zeros(14); M = zeros(14); G = zeros(14,3);
xi = [0.5*(1-sqrt(3/5)),0.5,0.5*(1+sqrt(3/5))];
weights = [5/18,4/9,5/18];
for k=1:3
    t=xi(k); w=weights(k)*L;
    H = [1-3*t^2+2*t^3,L*(t-2*t^2+t^3), ...
        3*t^2-2*t^3,L*(-t^2+t^3)];
    dH = [(-6*t+6*t^2)/L,1-4*t+3*t^2, ...
        (6*t-6*t^2)/L,-2*t+3*t^2];
    ddH = [(-6+12*t)/L^2,(-4+6*t)/L, ...
        (6-12*t)/L^2,(-2+6*t)/L];
    N=zeros(3,14); N(1,[1,13,7,14])=H;
    N(2,[2,6,8,12])=H; N(3,[3,5,9,11])=H.*[1,-1,1,-1];
    Ba=zeros(1,14); Ba([1,13,7,14])=dH;
    Bz=zeros(1,14); Bz([2,6,8,12])=ddH;
    By=zeros(1,14); By([3,5,9,11])=ddH.*[1,-1,1,-1];
    Bt=zeros(1,14); Bt([4,10])=[-1,1]/L;
    Nt=zeros(1,14); Nt([4,10])=[1-t,t];
    K=K+w*(sec.E*sec.A*(Ba.'*Ba)+sec.E*sec.Iz*(Bz.'*Bz) ...
        +sec.E*sec.Iy*(By.'*By)+sec.G*sec.J*(Bt.'*Bt));
    M=M+w*sec.rho*(sec.A*(N.'*N)+(sec.Iy+sec.Iz)*(Nt.'*Nt));
    G=G+w*sec.rho*sec.A*N.'*R;
end
K=(K+K.')/2; M=(M+M.')/2;
end
