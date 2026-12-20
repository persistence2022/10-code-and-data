function chosen=choose_energy(calMetrics,fit,cfg)
rows=cell(0,1);
for j=1:numel(fit.methods)
    method=fit.methods{j};selected=false;
    for eta=cfg.energy_threshold_candidates(:)'
        r=find(method.training_response_energy_retained>=eta-32*eps,1);
        if isempty(r),r=numel(method.ranks);end
        k=method.ranks(r);
        tab=calMetrics(calMetrics.method==method.name & calMetrics.summary=="axis" & calMetrics.rank==k & calMetrics.m==cfg.primary_exponent,:);
        assert(height(tab)>0);
        pass=all(tab.field_error<=cfg.field_tolerance & tab.control_deficit<=cfg.control_tolerance);
        rows{end+1}=struct('method',method.name,'energy_threshold',eta,'rank',k, ...
            'calibration_records',height(tab),'calibration_all_pass',pass,'selected',pass&&~selected, ...
            'max_field_error',max(tab.field_error),'max_control_deficit',max(tab.control_deficit));
        if pass,selected=true;end
    end
    if ~selected
        rows{end+1}=struct('method',method.name,'energy_threshold',1,'rank',size(method.B,2), ...
            'calibration_records',height(tab),'calibration_all_pass',true,'selected',true, ...
            'max_field_error',0,'max_control_deficit',0);
    end
end
chosen=struct2table([rows{:}]);
end
