function audit_geometry_mapping(projectRoot)
out=fileparts(mfilename('fullpath'));maxNumCompThreads(1);started=tic;
if nargin==0,projectRoot=fileparts(fileparts(out));end
fe=fullfile(projectRoot,'inputs','finite_element');
source=fullfile(fe,'matlab','results','paper_tower_baseline_1p0m','whole_tower_result.mat');
s=load(source,'result');r=s.result;m=r.Model;
j=jsondecode(fileread(fullfile(fe,'parameters','paper_tower_baseline_1p0m.json')));
assert(isequal([m.nodes.id],[j.nodes.id]));
modelXYZ=reshape([m.nodes.xyz],3,[])';jsonXYZ=reshape([j.nodes.xyz],3,[])';
jsonNodeError=max(abs(modelXYZ-jsonXYZ),[],'all');assert(jsonNodeError<1e-13);
obs=readtable(fullfile(projectRoot,'recovery','candidate_observations_1p0m.csv'));
G=readtable(fullfile(out,'physical_observation_geometry_5376.csv'));P=readtable(fullfile(out,'physical_member_geometry_224.csv'));
assert(height(G)==5376 && height(P)==224 && isequal(G.Point,(1:5376)'));
assert(isequal(G{:,{'Member','End_1I_2J','Angle_deg','Element'}},obs{:,{'Member','End_1I_2J','Angle_deg','Element'}}));
centerError=0;surfaceError=0;radiusError=0;memberError=0;
ids=double([m.nodes.id]);members=m.original_members;
for i=1:height(P)
 p=members([members.id]==P.Member(i));a=modelXYZ(ids==p.n1,:);b=modelXYZ(ids==p.n2,:);
 memberError=max(memberError,max(abs([a b]-P{i,{'XI_m','YI_m','ZI_m','XJ_m','YJ_m','ZJ_m'}})));
 assert(sum(G.Member==p.id)==24);
end
for i=1:height(G)
 p=members([members.id]==G.Member(i));c=r.ElementCache{G.Element(i)};
 if G.End_1I_2J(i)==1,node=p.n1;else,node=p.n2;end
 center=modelXYZ(ids==node,:);rad=c.Sec.D/2;
 surface=center+(c.R'*[0;rad*cosd(G.Angle_deg(i));rad*sind(G.Angle_deg(i))])';
 gc=G{i,{'CenterX_m','CenterY_m','CenterZ_m'}};gs=G{i,{'X_m','Y_m','Z_m'}};
 centerError=max(centerError,max(abs(center-gc)));surfaceError=max(surfaceError,max(abs(surface-gs)));
 radiusError=max(radiusError,abs(norm(gs-gc)-rad));
end
assert(max([centerError surfaceError radiusError memberError])<1e-12);
report=struct('status','PASSED','actual_matlab',version,'no_FE_solve',true,'no_formal_cache_read',true, ...
 'physical_members',224,'observation_points',5376,'observations_per_member',24, ...
 'JSON_vs_executed_model_node_coordinate_error_m',jsonNodeError, ...
 'physical_member_endpoint_error_m',memberError,'observation_center_error_m',centerError, ...
 'surface_point_vs_executed_element_frame_error_m',surfaceError,'surface_radius_error_m',radiusError, ...
 'observation_order_exactly_preserved',true,'elapsed_seconds',toc(started));
fid=fopen(fullfile(out,'geometry_mapping_validation.json'),'w','n','UTF-8');assert(fid>=0);
fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));fclose(fid);disp(report);
end
