function report = verify_independent_solver()
here=fileparts(mfilename('fullpath')); out=fullfile(here,'verification');
sec=struct('id',1,'A',0.01,'Iy',1e-4,'Iz',2e-4,'J',3e-4, ...
    'E',210e9,'G',80e9,'rho',7850,'D',0,'t',0);
L=10; n=8; model=straightBeam(L,n,sec);
model.fixed_nodes=1;model.n_modes=6;
model.load_cases=[lc('axial',[n+1,1,1000],[0,0,0]), ...
    lc('bending_y',[n+1,2,1000],[0,0,0]), ...
    lc('bending_z',[n+1,3,1000],[0,0,0]), ...
    lc('torsion',[n+1,4,1000],[0,0,0]), ...
    lc('gravity',zeros(0,3),[0,0,-9.80665])];
r=solve_whole_tower(model,fullfile(out,'cantilever'));
names=strings(0,1); expected=[]; actual=[]; tolerance=[];
add('axial_FL_EA',1000*L/(sec.E*sec.A),r.U(6*n+1,1),1e-9);
add('bending_y_FL3_3EIz',1000*L^3/(3*sec.E*sec.Iz),r.U(6*n+2,2),1e-9);
add('bending_z_FL3_3EIy',1000*L^3/(3*sec.E*sec.Iy),r.U(6*n+3,3),1e-9);
add('torsion_TL_GJ',1000*L/(sec.G*sec.J),r.U(6*n+4,4),1e-9);
q=-sec.rho*sec.A*9.80665;
add('uniform_gravity_qL4_8EI',q*L^4/(8*sec.E*sec.Iy),r.U(6*n+3,5),1e-9);
beta=1.875104068711961;
analytic=beta^2/(2*pi*L^2)*sqrt(sec.E*sec.Iy/(sec.rho*sec.A));
add('Euler_cantilever_first_frequency',analytic,r.ModalSummary.Frequency_Hz(1),2e-4);
add('total_mass',sec.rho*sec.A*L,r.Metadata.TotalMass_kg,1e-12);
model=straightBeam(L,n,sec);model.fixed_nodes=[1,n+1];model.n_modes=6;
model.elements(1).release(6)=true;model.elements(end).release(12)=true;
model.load_cases=lc('simply_supported_uniform',zeros(0,3),[0,1,0]);
r=solve_whole_tower(model,fullfile(out,'released_beam'));
q=sec.rho*sec.A;
add('released_beam_midspan_5qL4_384EI',5*q*L^4/(384*sec.E*sec.Iz),r.U(6*(n/2)+2),1e-9);
f1=pi/(2*L^2)*sqrt(sec.E*sec.Iz/(sec.rho*sec.A));
add('released_beam_frequency',f1,r.ModalSummary.Frequency_Hz(1),2e-4);
add('released_I_moment_zero',0,r.ElementEndForces.Mz_I_Nm(1),1e-7);
add('released_J_moment_zero',0,r.ElementEndForces.Mz_J_Nm(end),1e-7);
model=straightBeam(2,2,sec);model.fixed_nodes=1;model.n_modes=4;
model.nodes(4)=struct('id',4,'xyz',[2,1,0],'component','eccentric_mass');
model.rigid_links=struct('master',3,'slave',4);
model.point_masses=struct('node',4,'mass',100,'inertia',[4,5,6]);
model.load_cases=lc('eccentric_gravity',zeros(0,3),[0,0,-9.80665]);
r=solve_whole_tower(model,fullfile(out,'eccentric_mass'));
tip=r.U(13:18);slave=r.U(19:24);expectedSlave=[tip(1:3)+cross(tip(4:6),[0;1;0]);tip(4:6)];
add('rigid_offset_kinematics',0,norm(slave-expectedSlave),1e-12);
add('eccentric_gravity_support_Mx',100*9.80665,r.SupportReactions.RM1_Nm(1),1e-9);
add('eccentric_gravity_support_Fz',(100+2*sec.rho*sec.A)*9.80665,r.SupportReactions.RF3_N(1),1e-9);
relative=abs(actual-expected)./max(1,abs(expected));
nonzero=abs(expected)>0;relative(nonzero)=abs(actual(nonzero)-expected(nonzero))./abs(expected(nonzero));
passed=relative<=tolerance;
report=table(names,expected,actual,relative,tolerance,passed, ...
    'VariableNames',{'Test','Expected','Actual','RelativeOrAbsoluteError','Tolerance','Passed'});
writetable(report,fullfile(out,'analytical_verification.csv'));disp(report);
assert(all(passed),'WT:VerificationFailed','Independent solver analytical checks failed.');
    function add(name,e,a,t)
        names(end+1,1)=name;expected(end+1,1)=e;actual(end+1,1)=a;tolerance(end+1,1)=t;
    end
end
function model=straightBeam(L,n,sec)
nodes=repmat(struct('id',0,'xyz',[0,0,0],'component','beam'),n+1,1);
elements=repmat(struct('id',0,'n1',0,'n2',0,'section',1,'local_y',[0,1,0], ...
    'release',false(1,12),'component','beam','panel',1,'parent',1),n,1);
for j=1:n+1,nodes(j).id=j;nodes(j).xyz=[(j-1)*L/n,0,0];end
for j=1:n,elements(j).id=j;elements(j).n1=j;elements(j).n2=j+1;end
model=struct('nodes',nodes,'elements',elements,'sections',sec, ...
    'rigid_links',[],'point_masses',[],'fixed_nodes',1,'n_modes',6,'load_cases',[]);
end
function loadCase=lc(name,loads,gravity)
loadCase=struct('name',name,'nodal_loads',loads,'gravity',gravity,'gravity_components',[]);
end
