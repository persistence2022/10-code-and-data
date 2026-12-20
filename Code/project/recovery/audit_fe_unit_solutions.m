out=fileparts(mfilename('fullpath'));
base=fullfile(fileparts(out),'inputs','finite_element');
tags={'2p0m','1p0m'}; reports=struct([]);
for it=1:2
    tag=tags{it}; name=['paper_tower_baseline_' tag];
    d=load(fullfile(base,'matlab','results',name,'whole_tower_result.mat'),'result');
    r=d.result; model=r.Model; nodes=model.nodes;
    ids=double([nodes.id]); n=size(r.K,1);
    interface=find(ids==model.observation_nodes.transition_top);
    Bload=zeros(n,7); Bload(6*(interface-1)+(1:6),1:6)=eye(6);
    lower={'lattice_leg','lattice_brace','lattice_crossbar','transition'};
    for e=1:numel(model.elements)
        if ismember(model.elements(e).component,lower)
            c=r.ElementCache{e}; Bload(c.Dofs,7)=Bload(c.Dofs,7)+c.B.'*c.G*[0;0;1];
        end
    end
    for p=1:numel(model.point_masses)
        pm=model.point_masses(p);
        if ismember(pm.component,lower)
            ni=find(ids==pm.node); Bload(6*(ni-1)+3,7)=Bload(6*(ni-1)+3,7)+pm.mass;
        end
    end
    Kr=r.C.'*r.K*r.C; Fr=r.C.'*Bload;
    sc=1./sqrt(full(diag(Kr))); S=spdiags(sc,0,numel(sc),numel(sc));
    [R,flag]=chol(S*Kr*S); assert(flag==0);
    Q=S*(R\(R.'\(S*Fr)));
    for k=1:3, Q=Q+S*(R\(R.'\(S*(Fr-Kr*Q))));end
    U=r.C*Q;
    linearResidual=norm(Kr*Q-Fr,'fro')/norm(Fr,'fro');
    members=model.original_members;
    members=members(startsWith(string({members.component}),'lattice'));
    H=zeros(numel(members)*24,6); obs=zeros(size(H,1),5); qrow=0;
    endCoef=zeros(numel(members)*12,7); erow=0;
    for ip=1:numel(members)
        p=members(ip); inds=find([model.elements.parent]==p.id);
        ei=inds([model.elements(inds).n1]==p.n1);
        ej=inds([model.elements(inds).n2]==p.n2);
        for en=1:2
            if en==1,e=ei;t=0;else,e=ej;t=1;end
            c=r.ElementCache{e}; q=c.B*U(c.Dofs,:); L=c.Length;
            forces=c.K*q; forces(:,7)=forces(:,7)-c.G*[0;0;1];
            take=(en-1)*6+(1:6);
            endCoef(erow+(1:6),:)=forces(take,:);erow=erow+6;
            dH=[(-6*t+6*t^2)/L,1-4*t+3*t^2,(6*t-6*t^2)/L,-2*t+3*t^2];
            ddH=[(-6+12*t)/L^2,(-4+6*t)/L,(6-12*t)/L^2,(-2+6*t)/L];
            du=dH*q([1,13,7,14],1:6);
            dvv=ddH*q([2,6,8,12],1:6);
            dww=(ddH.*[1,-1,1,-1])*q([3,5,9,11],1:6);
            for ia=0:11
                theta=ia*pi/6; y=c.Sec.D/2*cos(theta);z=c.Sec.D/2*sin(theta);
                qrow=qrow+1;H(qrow,:)=c.Sec.E*(du-y*dvv-z*dww);
                obs(qrow,:)=[p.id,en,ia*30,e,c.Sec.D];
            end
        end
    end
    fit=readtable(fullfile(out,['recovered_endpoint_operator_' tag '.csv']));
    fitted=fit{:,6:12};
    assert(isequal(size(fitted),size(endCoef)));
    differences=endCoef-fitted;
    perColumn=sqrt(sum(differences.^2,1))./sqrt(sum(endCoef.^2,1));
    rec=struct('model',name,'K_shape',size(r.K),'M_shape',size(r.M),'constraint_C_shape',size(r.C), ...
        'saved_modes',size(r.Modes,2),'unit_solution_equation_relative_Frobenius',linearResidual, ...
        'nominal_H_shape',size(H),'nominal_H_rank',rank(H), ...
        'endpoint_coefficient_difference_vs_archived_fit_by_column',perColumn, ...
        'note','New 6 interface unit actions plus lower gravity; H is a new 12-angle physical-end strain-derived nominal operator, not the recovered original fatigue H. C is constraint transform, not damping.');
    if it==1,reports=rec;else,reports(end+1)=rec;end
    writematrix(H,fullfile(out,['candidate_nominal_H_' tag '.csv']));
    writetable(array2table(obs,'VariableNames',{'Member','End_1I_2J','Angle_deg','Element','Diameter_m'}),fullfile(out,['candidate_observations_' tag '.csv']));
end
fid=fopen(fullfile(out,'fe_unit_solution_evidence.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(reports,'PrettyPrint',true));fclose(fid);
disp(jsonencode(reports,'PrettyPrint',true));
