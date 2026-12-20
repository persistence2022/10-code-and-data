function audit_force_definition()
here=fileparts(mfilename('fullpath')); root=fileparts(here);
saved=load(fullfile(here,'results','paper_tower_baseline_2p0m','whole_tower_result.mat'),'result');
r=saved.result; model=r.Model; ne=numel(model.elements);
a=readtable(fullfile(root,'abaqus','results_2m','element_end_forces.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
out=fullfile(here,'force_definition_audit');if ~isfolder(out),mkdir(out);end
cols={'Fx_local_resisting','Fy_local_resisting','Fz_local_resisting', ...
    'Mx_local_resisting','My_local_resisting','Mz_local_resisting'};
report=table(); details=table();componentReport=table();
for c=1:numel(model.load_cases)
    lc=model.load_cases(c);name=string(lc.name);
    if name=="SELF_WEIGHT",continue;end
    aCase=a(a.load_case==name,:);
    if isempty(aCase),continue;end
    [~,ord]=sortrows([aCase.element_id,aCase.("end")],[1,2]);aCase=aCase(ord,:);
    assert(height(aCase)==2*ne && all(aCase.element_id==repelem((1:ne).',2)));
    Abaqus=reshape(aCase{:,cols}.',12,[]).';
    Kg=zeros(ne,12);P=Kg;Fe=Kg;
    for e=1:ne
        ec=r.ElementCache{e}; fe=zeros(14,1);
        selected=~isfield(lc,'gravity_components') || isempty(lc.gravity_components) ...
            || any(string(lc.gravity_components)==string(model.elements(e).component));
        if selected,fe=ec.G*reshape(lc.gravity,3,1);end
        ku=ec.K*ec.B*r.U(ec.Dofs,c);Kg(e,:)=ku(1:12).';Fe(e,:)=fe(1:12).';P(e,:)=Kg(e,:)-Fe(e,:);
    end
    diff=Abaqus-P; residualMinus=diff-Fe; residualPlus=diff+Fe;
    denom=max(1,norm(P,'fro'));
    report=[report;table(name,norm(diff,'fro')/denom,norm(residualMinus,'fro')/denom, ...
        norm(residualPlus,'fro')/denom,max(abs(diff),[],'all'), ...
        max(abs(residualMinus),[],'all'),max(abs(residualPlus),[],'all'), ...
        'VariableNames',{'Case','OriginalRelativeL2','MinusFeRelativeL2','PlusFeRelativeL2', ...
        'OriginalMaxAbs','MinusFeMaxAbs','PlusFeMaxAbs'})];
    for dof=1:12
        componentDenom=max(1,norm(P(:,dof)));
        componentReport=[componentReport;table(name,dof,norm(diff(:,dof))/componentDenom, ...
            norm(residualMinus(:,dof))/componentDenom,max(abs(diff(:,dof))), ...
            max(abs(residualMinus(:,dof))),max(abs(Fe(:,dof))), ...
            'VariableNames',{'Case','LocalDof','OriginalRelativeL2','MinusFeRelativeL2', ...
            'OriginalMaxAbs','MinusFeMaxAbs','MaxConsistentGravity'})];
    end
    if name=="CUT_ULS_09"
        [v,ix]=max(abs(diff),[],1);elements=ix(:);
        dof=(1:12).';lin=sub2ind(size(P),elements,dof);
        details=table(dof,elements,Abaqus(lin),P(lin),Fe(lin),diff(lin),residualMinus(lin), ...
            'VariableNames',{'LocalDof','Element','AbaqusMinusNFORC','MATLAB_KuMinusFe', ...
            'ConsistentGravityFe','DifferenceAbaqusMinusMATLAB','ResidualAfterSubtractFe'});
    end
end
writetable(report,fullfile(out,'case_force_definition_comparison.csv'));
writetable(componentReport,fullfile(out,'component_force_definition_comparison.csv'));
writetable(details,fullfile(out,'case09_max_discrepancy_details.csv'));
disp(report);disp(details);
end
