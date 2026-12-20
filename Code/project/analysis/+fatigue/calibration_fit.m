function restricted=calibration_fit(fit,cfg)
restricted=fit;
for a=1:numel(fit.methods)
    method=fit.methods{a};keep=numel(method.ranks);
    for eta=cfg.energy_threshold_candidates(:)'
        r=find(method.training_response_energy_retained>=eta-32*eps,1);
        if isempty(r),r=numel(method.ranks);end
        keep(end+1)=r;
    end
    keep=unique(keep,'sorted');
    restricted.methods{a}.ranks=method.ranks(keep);
    restricted.methods{a}.projectors=method.projectors(keep);
    restricted.methods{a}.training_response_energy_retained=method.training_response_energy_retained(keep);
end
end
