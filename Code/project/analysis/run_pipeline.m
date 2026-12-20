function run_pipeline(action)
if nargin==0,action='all';end
root=fileparts(mfilename('fullpath'));addpath(root);
p=fatigue.paths(root);rng(20261017,'twister');
switch lower(string(action))
    case "audit"
        audit_environment;
    case "prepare"
        fatigue.prepare(p);
    case {"smoke","smoke_final","formal"}
        fatigue.execute(p,char(action));
    case "validate"
        addpath(fullfile(root,'certificate','tests'),fullfile(root,'certificate','src'),fullfile(root,'validation_design'));
        run_certificate_tests;run_anchor_tests;run_dimension54_smoke;run_axis_wire_isolation;
        run_validation_design;
    case "statistics"
        addpath(fullfile(root,'postprocess'));run_formal_statistics;
    case "figures"
        addpath(fullfile(root,'figures_formal'));run_formal_figures;
    case "archive"
        addpath(fullfile(root,'mechanics'),fullfile(root,'mechanics','archive_aggregation'));
        audit_record_cache_identity('all');aggregate_archive;
    case "all"
        run_pipeline('audit');run_pipeline('prepare');run_pipeline('validate');
        run_pipeline('smoke');run_pipeline('smoke_final');run_pipeline('formal');run_pipeline('statistics');
        addpath(fullfile(root,'energy_only_baseline'));run_energy_only_baseline;
        run_pipeline('archive');run_pipeline('figures');
    otherwise
        error('Analysis:Action','Unsupported analysis action %s.',action);
end
end
