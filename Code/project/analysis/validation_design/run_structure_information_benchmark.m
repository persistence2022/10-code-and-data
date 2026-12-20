function run_structure_information_benchmark()
here=fileparts(mfilename('fullpath')); out=fullfile(here,'benchmark');
if ~exist(out,'dir'), mkdir(out); end
diary(fullfile(out,'matlab_execution.log')); cleanup=onCleanup(@()diary('off'));
cfg=struct('version','structure_information','seed',20261017, ...
 'source','new synthetic linearly elastic cantilever section benchmark', ...
 'scope','numerical implementation and information mechanism verification', ...
 'independent_real_source',false,'samples',2049,'cycles',8,'duration_s',8, ...
 'exponents',[3 5],'relative_check_tolerance',1e-10, ...
 'outer_radius_m',0.1,'inner_radius_m',0.09,'young_modulus_Pa',210e9, ...
 'single_amplitudes',[0 .02 .05 .1 .25 .5 1], ...
 'phase_angles_rad',linspace(0,pi,13),'rotation_angles_rad',linspace(0,pi/2,13), ...
 'two_amplitudes',[.1 .5 1],'two_phases_rad',[0 pi/4 pi/2 pi], ...
 'competition_gains',linspace(0,.5,21),'competition_amplitudes',[.01 .03 .05 .1], ...
 'competition_phases_rad',[0 pi/2 pi],'section_points',12);
writejson(fullfile(out,'design_before_results.json'),cfg);
rng(cfg.seed,'twister'); started=datetime('now','TimeZone','UTC'); total=tic;
fprintf('START %s\nMATLAB %s\n',string(started),version);
t=linspace(0,cfg.duration_s,cfg.samples)'; a=-cos(2*pi*t); ms=cfg.exponents;
radius=cfg.outer_radius_m; ri=cfg.inner_radius_m;
area=pi*(radius^2-ri^2); inertia=pi*(radius^4-ri^4)/4;
physical=struct('area_m2',area,'second_moment_m4',inertia, ...
 'unit_normalized_axial_MPa_to_N',1e6*area, ...
 'unit_normalized_bending_MPa_to_Nm',1e6*inertia/radius, ...
 'section_equation','sigma(theta,t) [MPa] = N/(A*1e6) + My*r*cos(theta)/(I*1e6) + Mz*r*sin(theta)/(I*1e6)', ...
 'boundary','linear prismatic cantilever subject to independently prescribed end axial force and end pure bending moments', ...
 'response','instantaneous section resultant mapping; no transient inertia or numerical FE solver required for this exact benchmark');
writejson(fullfile(out,'physical_model.json'),physical);
X={zeros(16,1),(1:20)',[0 0 1 1 0 0 -1 -1 0]',[-2 1 -3 5 -1 3 -4 4 -3 1 -2 3 2 6]',a};
labels=["zero","monotonic","plateaus","documented_reversals","eight_complete_cycles"];
for j=1:100, X{end+1}=randn(100+mod(j,31),1); labels(end+1)="random_"+j; end
checkrows=struct([]); rr=0;
for j=1:numel(X)
    for m=ms
        q=rfpower(X{j},m); r=stackpower(X{j},m);
        rr=rr+1; row=struct('case_id',labels(j),'m',m,'matlab_power',q, ...
          'independent_stack_power',r,'relative_difference',abs(q-r)/max(1,q));
        checkrows=appendrow(checkrows,row);
    end
end
checks=struct2table(checkrows);writetable(checks,fullfile(out,'independent_rainflow_checks.csv'));
assert(max(checks.relative_difference)<=cfg.relative_check_tolerance,'Independent rainflow mismatch.');
exacterr=zeros(1,2);
for j=1:2,exacterr(j)=abs(rfpower(a,ms(j))-cfg.cycles*2^ms(j))/(cfg.cycles*2^ms(j));end
assert(max(exacterr)<=cfg.relative_check_tolerance,'Known-wave analytic mismatch.');
tri=zeros(200,2); invariant=zeros(200,2); homogeneity=zeros(200,2);
for j=1:200
    x=randn(101,1);z=randn(101,1); scale=0.1+3*rand;
    for mm=1:2
        m=ms(mm);rx=rfpower(x,m)^(1/m);rz=rfpower(z,m)^(1/m);
        tri(j,mm)=(rfpower(x+z,m)^(1/m)-rx-rz)/max(1,rx+rz);
        invariant(j,mm)=abs(rfpower(x+2.3,m)-rfpower(x,m))/max(1,rfpower(x,m));
        homogeneity(j,mm)=abs(rfpower(scale*x,m)-scale^m*rfpower(x,m))/max(1,scale^m*rfpower(x,m));
    end
end
assert(max(tri,[],'all')<=cfg.relative_check_tolerance);
assert(max(invariant,[],'all')<=cfg.relative_check_tolerance);
assert(max(homogeneity,[],'all')<=cfg.relative_check_tolerance);
pairrows=struct([]); rr=0; pairsignals=table(t,a,a,-a,'VariableNames',{'time_s','retained_a','residual_A','residual_B'});
for m=ms
    rhoA=rfpower(a,m)^(1/m);rhoB=rfpower(-a,m)^(1/m);
    JA=[rfpower(2*a,m) 0]/cfg.duration_s; JB=fliplr(JA);
    expected=4^m; minimaxEstimate=[expected/2 expected/2];
    worstdef=max([1-JA(1)/max(JA),1-JB(1)/max(JB)]);
    minimaxerror=max([max(abs(minimaxEstimate-JA))/max(JA),max(abs(minimaxEstimate-JB))/max(JB)]);
    rr=rr+1;row=struct('m',m,'residual_root_A',rhoA,'residual_root_B',rhoB, ...
      'packet_equal',isequal(a,a)&&isequal(rhoA,rhoB),'A_J_plus',JA(1),'A_J_minus',JA(2), ...
      'B_J_plus',JB(1),'B_J_minus',JB(2),'expected_peak_J',expected, ...
      'canonical_selected_point',1,'worst_control_deficit',worstdef,'minimax_field_error',minimaxerror, ...
      'one_joint_sign_bit_distinguishes_pair',true);
    pairrows=appendrow(pairrows,row);
    assert(abs(JA(1)-expected)/expected<cfg.relative_check_tolerance);
    assert(isequal(rhoA,rhoB)&&abs(worstdef-1)<eps&&abs(minimaxerror-.5)<1e-12);
end
writetable(pairsignals,fullfile(out,'same_packet_signals.csv'));
writetable(struct2table(pairrows),fullfile(out,'same_packet_pair.csv'));
singlerows=struct([]);rr=0; H2=[1 1;1 -1];
for amp=cfg.single_amplitudes
 for phase=cfg.phase_angles_rad
    z=-amp*cos(2*pi*t+phase); full=[a z]*H2';pred=a*[1 1];
    for m=ms
        d=metrics(full,pred,z,H2(:,2),m,cfg.duration_s);
        rr=rr+1;d.case_id="single_"+rr;d.amplitude=amp;d.phase_rad=phase;
        singlerows=appendrow(singlerows,d);
    end
 end
end
writetable(struct2table(singlerows),fullfile(out,'single_residual_phase.csv'));
theta=(0:cfg.section_points-1)'*2*pi/cfg.section_points;
H=[ones(numel(theta),1) cos(theta) sin(theta)]; multrows=struct([]);rr=0;
invarianceMax=0;
for amp=cfg.two_amplitudes
 for phase=cfg.two_phases_rad
    Z=[-amp*cos(2*pi*t),-amp*cos(2*pi*t+phase)]; full=[a Z]*H';pred=a*ones(1,numel(theta));
    for angle=cfg.rotation_angles_rad
        R=[cos(angle) -sin(angle);sin(angle) cos(angle)]; W=Z*R;G=H(:,2:3)*R;
        invrel=norm(W*G'-Z*H(:,2:3)','fro')/max(1,norm(Z*H(:,2:3)','fro'));
        invarianceMax=max(invarianceMax,invrel);
        for m=ms
            d=metrics(full,pred,W,G,m,cfg.duration_s);
            rr=rr+1;d.case_id="rotation_"+rr;d.amplitude=amp;d.phase_rad=phase;d.rotation_rad=angle;d.field_reconstruction_relative=invrel;
            multrows=appendrow(multrows,d);
        end
    end
 end
end
assert(invarianceMax<cfg.relative_check_tolerance);
writetable(struct2table(multrows),fullfile(out,'residual_rotation.csv'));
comprows=struct([]);rr=0;
for amp=cfg.competition_amplitudes
 for phase=cfg.competition_phases_rad
  z=-amp*cos(2*pi*t+phase);
  for gain=cfg.competition_gains
    pred=a*[1+gain 1-gain];full=pred+z*[1 -1];
    for m=ms
        d=metrics(full,pred,z,[1;-1],m,cfg.duration_s);
        rr=rr+1;d.case_id="competition_"+rr;d.amplitude=amp;d.phase_rad=phase;d.retained_bending_gain=gain;
        comprows=appendrow(comprows,d);
    end
  end
 end
end
writetable(struct2table(comprows),fullfile(out,'spatial_competition.csv'));
summary=struct('status','EXECUTED_AND_CHECKED','actual_matlab',version, ...
 'started_utc',string(started),'finished_utc',string(datetime('now','TimeZone','UTC')), ...
 'elapsed_s',toc(total),'single_process',true,'parallel_workers',0, ...
 'source','new analytic and synthetic benchmark, not an independent empirical data source', ...
 'independent_rainflow_cases',height(checks),'max_independent_rainflow_relative_difference',max(checks.relative_difference), ...
 'max_known_wave_relative_difference',max(exacterr), ...
 'max_triangle_relative_excess',max(tri,[],'all'), ...
 'max_constant_invariance_relative_error',max(invariant,[],'all'), ...
 'max_homogeneity_relative_error',max(homogeneity,[],'all'), ...
 'same_packet_rows',numel(pairrows),'phase_rows',numel(singlerows),'rotation_rows',numel(multrows), ...
 'competition_rows',numel(comprows),'max_rotation_field_relative_error',invarianceMax, ...
 'max_single_triangle_excess',max([singlerows.triangle_excess_relative_peak_root]), ...
 'max_multi_triangle_excess',max([multrows.triangle_excess_relative_peak_root]), ...
 'max_interval_violation_relative_peak',max([[singlerows.interval_violation],[multrows.interval_violation],[comprows.interval_violation]]), ...
 'max_field_bound_violation',max([[singlerows.field_bound_violation],[multrows.field_bound_violation],[comprows.field_bound_violation]]), ...
 'max_control_bound_violation',max([[singlerows.control_bound_violation],[multrows.control_bound_violation],[comprows.control_bound_violation]]));
assert(summary.max_interval_violation_relative_peak<=cfg.relative_check_tolerance);
assert(summary.max_field_bound_violation<=cfg.relative_check_tolerance);
assert(summary.max_control_bound_violation<=cfg.relative_check_tolerance);
writejson(fullfile(out,'run_summary.json'),summary);
save(fullfile(out,'benchmark_native.mat'),'cfg','physical','pairrows','singlerows','multrows','comprows','checks','summary','-v7.3');
disp(summary);fprintf('COMPLETE\n');
end
function d=metrics(full,pred,W,G,m,T)
rfull=rfroots(full,m);rhat=rfroots(pred,m);rho=rfroots(W,m);E=abs(G)*rho;
oracle=rfroots(W*G',m);J=rfull.^m/T;Jhat=rhat.^m/T;
lo=max(0,rhat-E).^m/T;hi=(rhat+E).^m/T;
olo=max(0,rhat-oracle).^m/T;ohi=(rhat+oracle).^m/T;
[eb,cb]=boxbounds(Jhat,lo,hi);[oe,oc]=boxbounds(Jhat,olo,ohi);
[M,ptrue]=max(J);[Mh,phat]=max(Jhat);Ml=max(lo);Mu=max(hi);
if M==0,ef=0;cd=0;iv=0;else,ef=max(abs(J-Jhat))/M;cd=1-J(phat)/M;iv=max([lo-J;J-hi])/M;end
if Mu==0, olde=0;oldc=0;elseif Ml==0,olde=Inf;oldc=1-lo(phat)/Mu;else,olde=max(max(hi-Jhat,Jhat-lo))/Ml;oldc=1-lo(phat)/Mu;end
sj=sort(J,'descend');sh=sort(Jhat,'descend');
d=struct('m',m,'field_error',ef,'control_deficit',cd,'field_certificate',eb,'control_certificate',cb, ...
 'old_field_certificate',olde,'old_control_certificate',oldc, ...
 'oracle_field_certificate',oe,'oracle_control_certificate',oc, ...
 'accepted_axis',eb<=.05&&cb<=.05,'accepted_oracle',oe<=.05&&oc<=.05, ...
 'actual_pass',ef<=.05&&cd<=.05,'true_peak',M,'predicted_peak',Mh, ...
 'true_control_point',ptrue,'predicted_control_point',phat, ...
 'true_competition_gap',(sj(1)-sj(2))/max(1e-300,sj(1)), ...
 'predicted_competition_gap',(sh(1)-sh(2))/max(1e-300,sh(1)), ...
 'triangle_excess_relative_peak_root',max(E-oracle)/max(1e-300,max(rfull)), ...
 'max_axis_residual_root',max(E),'max_oracle_residual_root',max(oracle), ...
 'interval_violation',iv,'field_bound_violation',ef-eb,'control_bound_violation',cd-cb);
end
function [e,c]=boxbounds(j,lo,hi)
ml=max(lo);[~,p]=max(j);
if max(hi)==0,e=0;c=0;return,end
if ml==0,e=Inf;else,e=max(max((j-lo)/ml,(hi-j)./max(hi,ml)));end
other=hi;other(p)=0;uo=max(other);
if uo==0,c=0;else,c=max(0,1-lo(p)/uo);end
end
function r=rfroots(X,m)
r=zeros(size(X,2),1);for j=1:size(X,2),r(j)=rfpower(X(:,j),m)^(1/m);end
end
function d=rfpower(x,m)
if numel(x)<2||all(x==x(1)),d=0;return,end
c=rainflow(x);d=sum(c(:,1).*c(:,2).^m);
end
function d=stackpower(x,m)
x=x(:);x=x([true;diff(x)~=0]);
if numel(x)<2,d=0;return,end
dx=diff(x);v=x([true;dx(1:end-1).*dx(2:end)<0;true]);
s=zeros(size(v));n=0;d=0;
for k=1:numel(v)
 n=n+1;s(n)=v(k);
 while n>=3
    old=abs(s(n-1)-s(n-2));new=abs(s(n)-s(n-1));
    if new<old,break,end
    if n==3
        d=d+0.5*old^m;s(1:2)=s(2:3);n=2;
    else
        d=d+old^m;s(n-2)=s(n);n=n-2;
    end
 end
end
if n>=2,d=d+sum(0.5*abs(diff(s(1:n))).^m);end
end
function writejson(path,s)
fid=fopen(path,'w','n','UTF-8');fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);
end
function rows=appendrow(rows,row)
if isempty(rows),rows=row;else,rows(end+1)=row;end
end
