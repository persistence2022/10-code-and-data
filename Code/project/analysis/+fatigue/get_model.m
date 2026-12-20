function model=get_model(id,p,prepared,cfg)
model=struct('id',char(id));
if strcmp(id,'single6')
    model.H=prepared.H;model.C=prepared.C;model.q_field='q';model.mean_field='mu';
    model.source=fullfile(p.recovery,'candidate_nominal_H_1p0m.csv');
    model.ranks=cfg.single6_ranks(:)';
else
    model.source=fullfile(p.root,'mechanics','multistation_operator_midpoint.mat');
    s=load(model.source,'H');model.H=s.H/1e6;
    model.C=prepared.Cmulti;model.q_field='q_multi';model.mean_field='mu_multi';
    model.ranks=cfg.multilevel54_ranks(:)';
end
model.dimension=size(model.H,2);model.points=size(model.H,1);
model.H_sha256=fatigue.sha256(model.source,'file');
model.response_rank=rank(model.H);
end
