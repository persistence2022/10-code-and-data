function result = solve_whole_tower(modelInput, outputDirectory)
started=tic;
if isstruct(modelInput)
    model=modelInput; source='in-memory model'; inputSHA256='';
else
    source=char(modelInput); model=jsondecode(fileread(source)); inputSHA256=hashFile(source);
end
if nargin<2 || isempty(outputDirectory)
    outputDirectory=fullfile(fileparts(mfilename('fullpath')),'output');
end
if ~isfolder(outputDirectory), mkdir(outputDirectory); end
nodes=model.nodes; elements=model.elements; sections=model.sections;
nNode=numel(nodes); nElem=numel(elements); nPhysical=6*nNode;
nodeIDs=double([nodes.id].'); sectionIDs=double([sections.id].');
assert(numel(unique(nodeIDs))==nNode,'WT:NodeIDs','Duplicate node IDs.');
assert(numel(unique([elements.id]))==nElem,'WT:ElementIDs','Duplicate element IDs.');
assert(numel(unique(sectionIDs))==numel(sections),'WT:SectionIDs','Duplicate section IDs.');
xyz=zeros(nNode,3);
for i=1:nNode, xyz(i,:)=reshape(nodes(i).xyz,1,3); end
nodeMap=containers.Map(num2cell(nodeIDs),num2cell(1:nNode));
sectionMap=containers.Map(num2cell(sectionIDs),num2cell(1:numel(sections)));
releasedCounts=zeros(nElem,1);
for e=1:nElem
    assert(numel(elements(e).release)==12,'WT:Release','release requires 12 bools.');
    releasedCounts(e)=nnz(elements(e).release);
end
nInternal=2*nElem+sum(releasedCounts); nTotal=nPhysical+nInternal;
elementCache=cell(nElem,1); tripletI=cell(nElem,1); tripletJ=tripletI;
tripletK=tripletI; tripletM=tripletI;
position=nPhysical; elementMass=zeros(nElem,1); elementLength=zeros(nElem,1);
for e=1:nElem
    elem=elements(e); a=nodeMap(double(elem.n1)); b=nodeMap(double(elem.n2));
    sec=sections(sectionMap(double(elem.section)));
    assert(all([sec.A,sec.Iy,sec.Iz,sec.J,sec.E,sec.G,sec.rho]>0));
    [ke,me,ge,R,L]=wt_beam14(xyz(a,:),xyz(b,:),elem.local_y,sec);
    physicalDofs=[6*(a-1)+(1:6),6*(b-1)+(1:6)];
    nr=releasedCounts(e); internalDofs=position+(1:2+nr); position=position+2+nr;
    dofs=[physicalDofs,internalDofs]; B=zeros(14,numel(dofs));
    B(1:12,1:12)=blkdiag(R,R,R,R); B(13,13)=1; B(14,14)=1;
    releases=find(logical(elem.release(:)));
    for r=1:nr, B(releases(r),:)=0; B(releases(r),14+r)=1; end
    [ii,jj]=ndgrid(dofs,dofs);
    kg=B.'*ke*B; mg=B.'*me*B;
    tripletI{e}=ii(:); tripletJ{e}=jj(:); tripletK{e}=kg(:); tripletM{e}=mg(:);
    elementCache{e}=struct('Dofs',dofs,'B',B,'K',ke,'M',me,'G',ge, ...
        'R',R,'Length',L,'Release',releases,'Sec',sec,'Nodes',[a,b]);
    elementMass(e)=sec.rho*sec.A*L; elementLength(e)=L;
end
assert(position==nTotal);
I=vertcat(tripletI{:}); J=vertcat(tripletJ{:});
K=sparse(I,J,vertcat(tripletK{:}),nTotal,nTotal);
M=sparse(I,J,vertcat(tripletM{:}),nTotal,nTotal);
if ~isfield(model,'point_masses'), model.point_masses=[]; end
pointMassTotal=0;
for p=1:numel(model.point_masses)
    pm=model.point_masses(p); idx=nodeMap(double(pm.node)); dof=6*(idx-1)+(1:6);
    assert(pm.mass>=0 && all(pm.inertia>=0));
    M(dof,dof)=M(dof,dof)+diag([pm.mass*[1,1,1],reshape(pm.inertia,1,3)]);
    pointMassTotal=pointMassTotal+pm.mass;
end
K=(K+K.')/2; M=(M+M.')/2;
[C,root,groundRoots]=constraintTransform(model,xyz,nodeMap,nInternal);
Kr=C.'*K*C; Mr=C.'*M*C;
rowK=full(max(abs(Kr),[],2)); rowM=full(max(abs(Mr),[],2));
inactive=rowK==0 & rowM==0;
assert(~any(rowK==0 & rowM>0),'WT:FreeMassDOF', ...
    'A physical mass DOF has zero stiffness; model contains an unrestrained mode.');
C=C(:,~inactive); Kr=Kr(~inactive,~inactive); Mr=Mr(~inactive,~inactive);
assert(all(diag(Kr)>0),'WT:BadStiffness','Nonpositive stiffness diagonal.');
scale=1./sqrt(full(diag(Kr))); S=spdiags(scale,0,numel(scale),numel(scale));
Ks=S*Kr*S; Ms=S*Mr*S; Ks=(Ks+Ks.')/2; Ms=(Ms+Ms.')/2;
[cholK,flag]=chol(Ks);
assert(flag==0,'WT:Mechanism','Constrained stiffness is not positive definite.');
if ~isfield(model,'load_cases'), model.load_cases=[]; end
nLoad=numel(model.load_cases); F=zeros(nTotal,nLoad);
gravityMask=false(nElem,nLoad); pointGravityMask=false(numel(model.point_masses),nLoad);
for c=1:nLoad
    lc=model.load_cases(c); loads=double(lc.nodal_loads);
    for j=1:size(loads,1)
        id=nodeMap(loads(j,1)); dof=loads(j,2); assert(dof>=1 && dof<=6);
        F(6*(id-1)+dof,c)=F(6*(id-1)+dof,c)+loads(j,3);
    end
    gravity=reshape(lc.gravity,3,1);
    for e=1:nElem
        if selectedComponent(lc,string(elements(e).component))
            cache=elementCache{e}; F(cache.Dofs,c)=F(cache.Dofs,c)+cache.B.'*cache.G*gravity;
            gravityMask(e,c)=true;
        end
    end
    for p=1:numel(model.point_masses)
        pm=model.point_masses(p); id=nodeMap(double(pm.node));
        if selectedComponent(lc,string(nodes(id).component))
            dof=6*(id-1)+(1:3); F(dof,c)=F(dof,c)+pm.mass*gravity;
            pointGravityMask(p,c)=true;
        end
    end
end
Fr=C.'*F; Q=S*(cholK\(cholK.'\(S*Fr)));
for k=1:3
    residual=Fr-Kr*Q;
    if isempty(residual) || max(abs(residual),[],'all')<1e-11*max(1,max(abs(Fr),[],'all')), break; end
    Q=Q+S*(cholK\(cholK.'\(S*residual)));
end
U=C*Q; reactions=K*U-F;
displacementTable=table(); reactionTable=table(); forceTable=table(); auditTable=table(); equilibriumTable=table();
for c=1:nLoad
    caseName=string(model.load_cases(c).name); un=reshape(U(1:nPhysical,c),6,[]).';
    rr=reshape(reactions(1:nPhysical,c),6,[]).';
    displacementTable=[displacementTable;table(repmat(caseName,nNode,1),nodeIDs, ...
        un(:,1),un(:,2),un(:,3),un(:,4),un(:,5),un(:,6), ...
        'VariableNames',{'Case','Node','U1_m','U2_m','U3_m','UR1_rad','UR2_rad','UR3_rad'})];
    support=zeros(numel(groundRoots),6);
    for j=1:numel(groundRoots)
        rt=groundRoots(j); members=find(root==rt);
        for nd=reshape(members,1,[])
            B=rigidBlock(xyz(nd,:)-xyz(rt,:)); support(j,:)=support(j,:)+(B.'*rr(nd,:).').';
        end
    end
    reactionTable=[reactionTable;table(repmat(caseName,numel(groundRoots),1),nodeIDs(groundRoots), ...
        support(:,1),support(:,2),support(:,3),support(:,4),support(:,5),support(:,6), ...
        'VariableNames',{'Case','Node','RF1_N','RF2_N','RF3_N','RM1_Nm','RM2_Nm','RM3_Nm'})];
    fend=zeros(nElem,12); maxReleasedForce=0; maxInternalForce=0;
    for e=1:nElem
        cache=elementCache{e}; qlocal=cache.B*U(cache.Dofs,c); flocal=zeros(14,1);
        if gravityMask(e,c), flocal=cache.G*reshape(model.load_cases(c).gravity,3,1); end
        p=cache.K*qlocal-flocal; fend(e,:)=p(1:12).';
        maxInternalForce=max(maxInternalForce,max(abs(p(13:14))));
        if ~isempty(cache.Release), maxReleasedForce=max(maxReleasedForce,max(abs(p(cache.Release)))); end
    end
    currentForces=array2table([double([elements.id].'),fend], ...
        'VariableNames',{'Element','N_I_N','Vy_I_N','Vz_I_N','T_I_Nm','My_I_Nm','Mz_I_Nm', ...
        'N_J_N','Vy_J_N','Vz_J_N','T_J_Nm','My_J_Nm','Mz_J_Nm'});
    currentForces.Case=repmat(caseName,nElem,1);
    forceTable=[forceTable;currentForces];
    physicalForce=zeros(nNode,6);
    for j=1:size(model.load_cases(c).nodal_loads,1)
        row=model.load_cases(c).nodal_loads(j,:); physicalForce(nodeMap(double(row(1))),row(2))= ...
            physicalForce(nodeMap(double(row(1))),row(2))+row(3);
    end
    applied=sum(physicalForce(:,1:3),1); appliedMoment=sum(physicalForce(:,4:6)+cross(xyz,physicalForce(:,1:3),2),1);
    g=reshape(model.load_cases(c).gravity,1,3);
    for e=find(gravityMask(:,c)).'
        ca=elementCache{e}; fg=elementMass(e)*g; center=mean(xyz(ca.Nodes,:),1);
        applied=applied+fg; appliedMoment=appliedMoment+cross(center,fg);
    end
    for p=find(pointGravityMask(:,c)).'
        pm=model.point_masses(p); fg=pm.mass*g;
        applied=applied+fg; appliedMoment=appliedMoment+cross(xyz(nodeMap(double(pm.node)),:),fg);
    end
    sumReaction=sum(support(:,1:3),1);
    sumReactionMoment=sum(support(:,4:6)+cross(xyz(groundRoots,:),support(:,1:3),2),1);
    forceError=norm(applied+sumReaction); momentError=norm(appliedMoment+sumReactionMoment);
    balance=array2table([applied,appliedMoment,sumReaction,sumReactionMoment,forceError,momentError], ...
        'VariableNames',{'AppliedFx_N','AppliedFy_N','AppliedFz_N', ...
        'AppliedMx_Nm','AppliedMy_Nm','AppliedMz_Nm', ...
        'ReactionFx_N','ReactionFy_N','ReactionFz_N', ...
        'ReactionMx_Nm','ReactionMy_Nm','ReactionMz_Nm', ...
        'ForceImbalance_N','MomentImbalance_Nm'});
    balance.Case=caseName; equilibriumTable=[equilibriumTable;balance];
    relativeForce=forceError/max(1,norm(applied)); relativeMoment=momentError/max(1,norm(appliedMoment));
    freeResidual=norm(Kr*Q(:,c)-Fr(:,c),inf)/max(1,norm(Fr(:,c),inf));
    auditTable=[auditTable;table(caseName,freeResidual,relativeForce,relativeMoment,maxReleasedForce,maxInternalForce, ...
        'VariableNames',{'Case','RelativeEquationResidual','RelativeForceBalance','RelativeMomentBalance', ...
        'MaxReleasedAction','MaxAxialInternalResidual'})];
end
nRequested=double(model.n_modes); nModes=min(nRequested,size(Ks,1)-1);
if nModes>0
    options=struct('tol',1e-11,'maxit',3000,'disp',0);
    options.p=min(size(Ks,1),max(4*nModes+12,40));
    [V,D,eigenFlag]=eigs(Ms,Ks,nModes,'largestreal',options);
    mu=real(diag(D)); assert(all(mu>0),'WT:Eigenvalue','Nonpositive modal reciprocal.');
    [lambda,order]=sort(1./mu); V=V(:,order); modes=C*S*V;
    modalResidual=zeros(nModes,1); modalMass=zeros(nModes,1);
    for k=1:nModes
        modalMass(k)=modes(:,k).'*M*modes(:,k); modes(:,k)=modes(:,k)/sqrt(modalMass(k));
        vk=S*V(:,k); res=Kr*vk-lambda(k)*Mr*vk;
        modalResidual(k)=norm(res)/max(1,norm(Kr*vk)+norm(lambda(k)*Mr*vk));
        [~,idx]=max(abs(modes(1:nPhysical,k))); if modes(idx,k)<0,modes(:,k)=-modes(:,k);end
    end
    frequencies=sqrt(lambda)/(2*pi);
else
    eigenFlag=0; lambda=[]; frequencies=[]; modes=zeros(nTotal,0);modalResidual=[];
end
modeTable=table((1:nModes).',frequencies,lambda,modalResidual, ...
    'VariableNames',{'Mode','Frequency_Hz','OmegaSquared','RelativeEigenResidual'});
modeShapeTable=table();
for k=1:nModes
    shape=reshape(modes(1:nPhysical,k),6,[]).';
    modeShapeTable=[modeShapeTable;array2table([k*ones(nNode,1),nodeIDs,shape], ...
        'VariableNames',{'Mode','Node','U1','U2','U3','UR1','UR2','UR3'})];
end
result=struct('Source',source,'Model',model,'K',K,'M',M,'C',C,'U',U,'F',F, ...
    'Reactions',reactions,'ElementCache',{elementCache},'Modes',modes, ...
    'Displacements',displacementTable,'SupportReactions',reactionTable, ...
    'ElementEndForces',forceTable,'StaticAudit',auditTable,'GlobalEquilibrium',equilibriumTable,'ModalSummary',modeTable, ...
    'ModeShapes',modeShapeTable);
metadata=struct('MATLABVersion',version,'Release',version('-release'), ...
    'InputSource',source,'InputSHA256',inputSHA256, ...
    'ElementFormulation','14-DOF cubic Euler-Bernoulli; 3-point Gauss', ...
    'ReleaseFormulation','Independent local end DOFs; no mass condensation', ...
    'NodeCount',nNode,'ElementCount',nElem,'PhysicalDOFCount',nPhysical, ...
    'InternalDOFCount',nInternal,'ReducedDOFCount',size(C,2), ...
    'DroppedEmptyDOFCount',nnz(inactive),'ElementMass_kg',sum(elementMass), ...
    'PointMass_kg',pointMassTotal,'TotalMass_kg',sum(elementMass)+pointMassTotal, ...
    'StaticCaseCount',nLoad,'RequestedModes',nRequested,'ExportedModes',nModes,'EigenSolverFlag',eigenFlag, ...
    'ElapsedSeconds',toc(started),'CompletedAt',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')));
result.Metadata=metadata;
writetable(displacementTable,fullfile(outputDirectory,'node_displacements.csv'));
writetable(reactionTable,fullfile(outputDirectory,'support_reactions.csv'));
writetable(forceTable,fullfile(outputDirectory,'element_end_forces.csv'));
writetable(auditTable,fullfile(outputDirectory,'static_audit.csv'));
writetable(equilibriumTable,fullfile(outputDirectory,'global_equilibrium.csv'));
writetable(modeTable,fullfile(outputDirectory,'modal_summary.csv'));
writetable(modeShapeTable,fullfile(outputDirectory,'mode_shapes.csv'));
fid=fopen(fullfile(outputDirectory,'run_metadata.json'),'w','n','UTF-8');
assert(fid>=0); fprintf(fid,'%s',jsonencode(metadata,'PrettyPrint',true));fclose(fid);
save(fullfile(outputDirectory,'whole_tower_result.mat'),'result','-v7.3');
fprintf('MATLAB whole tower: %d nodes, %d beams, %d released/internal DOFs, mass %.6f kg\n', ...
    nNode,nElem,nInternal,metadata.TotalMass_kg);
disp(modeTable);disp(auditTable);
assert(eigenFlag==0,'WT:EigenConvergence','Modal solver did not converge.');
assert(isempty(auditTable) || max(auditTable.RelativeEquationResidual)<1e-7, ...
    'WT:StaticResidual','Static equation residual exceeds 1e-7.');
assert(isempty(modalResidual) || max(modalResidual)<1e-6,'WT:ModalResidual','Modal residual exceeds 1e-6.');
end
function digest=hashFile(path)
fid=fopen(path,'rb'); assert(fid>=0,'WT:InputHash','Cannot open model input.');
cleanup=onCleanup(@()fclose(fid));
bytes=fread(fid,Inf,'*uint8');
hasher=java.security.MessageDigest.getInstance('SHA-256');
hasher.update(typecast(bytes,'int8'));
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end
function keep=selectedComponent(loadCase,component)
keep=~isfield(loadCase,'gravity_components') || isempty(loadCase.gravity_components) ...
    || any(string(loadCase.gravity_components)==component);
end
function B=rigidBlock(offset)
r=offset(:); skew=[0,-r(3),r(2);r(3),0,-r(1);-r(2),r(1),0];
B=[eye(3),-skew;zeros(3),eye(3)];
end
function [C,root,groundRoots]=constraintTransform(model,xyz,nodeMap,nInternal)
n=size(xyz,1); parent=(1:n).';
if isfield(model,'rigid_links')
    for j=1:numel(model.rigid_links)
        link=model.rigid_links(j); a=nodeMap(double(link.master)); b=nodeMap(double(link.slave));
        assert(a~=b && parent(b)==b,'WT:RigidLink','Duplicate slave or self-link.');parent(b)=a;
    end
end
root=zeros(n,1);
for j=1:n
    a=j; visited=false(n,1);
    while parent(a)~=a
        assert(~visited(a),'WT:RigidCycle','Rigid link cycle.');visited(a)=true;a=parent(a);
    end
    root(j)=a;
end
fixed=arrayfun(@(id)nodeMap(double(id)),reshape(model.fixed_nodes,[],1));
groundRoots=unique(root(fixed)); independentRoots=setdiff(unique(root),groundRoots);
columns=zeros(n,1);columns(independentRoots)=1:numel(independentRoots);
nReducedPhysical=6*numel(independentRoots);
C=sparse(6*n+nInternal,nReducedPhysical+nInternal);
for j=1:n
    a=root(j); if columns(a)==0,continue;end
    rr=6*(j-1)+(1:6);cc=6*(columns(a)-1)+(1:6);
    C(rr,cc)=rigidBlock(xyz(j,:)-xyz(a,:));
end
C(6*n+(1:nInternal),nReducedPhysical+(1:nInternal))=speye(nInternal);
end
