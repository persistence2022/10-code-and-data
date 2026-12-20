function check_mechanics(data, allRecords, fast)
if nargin<1 || isempty(data), data=fileparts(fileparts(mfilename('fullpath'))); end
if nargin<2, allRecords=false; end
if nargin<3, fast=false; end
here=fileparts(mfilename('fullpath')); project=fullfile(data,'project');
out=here;
if allRecords, out=fullfile(here,'complete'); if ~isfolder(out), mkdir(out); end, end
if fast, NET.addAssembly(fullfile(here,'SpatialCycles.dll')); end
mech=fullfile(project,'analysis','mechanics');
archive=fullfile(mech,'archive_aggregation');
M=readtable(fullfile(archive,'aggregation_manifest.csv'),'TextType','string');
obs=readtable(fullfile(project,'recovery','candidate_observations_1p0m.csv'));
member=obs.Member;
assert(height(M)==342 && height(obs)==5376 && numel(unique(member))==224);
if ~allRecords
 M=M(M.local_seed==1 & M.validation_block~="diagnostic",:);
 assert(height(M)==56 && numel(unique(M.validation_block))==17);
end
H1=readmatrix(fullfile(project,'recovery','candidate_nominal_H_1p0m.csv'))/1e6;
H2=readmatrix(fullfile(project,'recovery','candidate_nominal_H_2p0m.csv'))/1e6;
[A1,report1]=solver_map(project,1,H1);
[A2,report2]=solver_map(project,2,H2);
writetable(struct2table([report1;report2]),fullfile(out,'solver_checks.csv'));
disp([report1;report2]);
loadH=@(v)load(fullfile(mech,['multistation_operator_' v '.mat']),'H');
Q=loadH('quarter'); T=loadH('three_quarter'); P=loadH('midpoint');
operators={A1,A2,H2,Q.H/1e6,T.H/1e6,P.H/1e6};
names=["Abaqus1m","Abaqus2m","MATLAB2m","Quarter","ThreeQuarter","MidpointCheck"];
allrows=cell(height(M),1); start=tic;
for n=1:height(M)
 id=M.record_id(n); source=load(fullfile(project,'analysis','cache','records',id+".mat"),'q','q_multi','mu','mu_multi','T','record_sha256');
 assert(strcmpi(source.record_sha256,M.matrix_sha256(n)));
 S=load(fullfile(project,'analysis','cache','truth','single6',id+".mat"),'full');
 Z=load(fullfile(project,'analysis','cache','truth','multilevel54',id+".mat"),'full');
 assert(strcmpi(S.full.source_sha256,M.matrix_sha256(n)) && strcmpi(Z.full.source_sha256,M.matrix_sha256(n)));
 cases=cell(6,2);
 for variant=1:6
  if variant<=3, q=source.q-source.mu; ref=S.full.J; else, q=source.q_multi-source.mu_multi; ref=Z.full.J; end
  J=compute_field(q,operators{variant},source.T,fast);
  for k=1:2
   v=J(:,k); truth=ref(:,k); [b,ic]=max(truth); [a,iv]=max(v);
   field=max(abs(v-truth))/b;
   if variant==6, assert(field<1e-10,'Midpoint field mismatch'); end
   cases{variant,k}=struct('record_id',id,'block',M.validation_block(n),'m',2*k+1, ...
   'variant',names(variant),'field_difference',field,'peak_bias',a/b-1, ...
   'controller_change',double(member(ic)~=member(iv)),'point_change',double(ic~=iv), ...
   'ref_member',member(ic),'variant_member',member(iv),'ref_point',ic,'variant_point',iv, ...
   'deficit_in_reference',1-truth(iv)/b,'deficit_in_variant',1-v(ic)/a, ...
   'ref_peak',b,'variant_peak',a);
  end
 end
 allrows{n}=struct2table(vertcat(cases{:}));
 if n==1 || mod(n,8)==0 || n==height(M)
  fprintf('Completed %d/%d records in %.1f seconds\n',n,height(M),toc(start));
  writetable(vertcat(allrows{1:n}),fullfile(out,'mechanical_contrasts.csv'));
 end
end
D=vertcat(allrows{:}); summaries=cell(6,2);
for i=1:6
 for k=1:2
  d=D(D.variant==names(i)&D.m==2*k+1,:);
  [largest,ix]=max(d.field_difference);
  summaries{i,k}=struct('variant',names(i),'m',2*k+1,'records',height(d), ...
  'median_field_difference',median(d.field_difference),'max_field_difference',largest, ...
  'largest_difference_record',d.record_id(ix),'max_abs_peak_bias',max(abs(d.peak_bias)), ...
  'changed_members',sum(d.controller_change),'changed_points',sum(d.point_change), ...
  'max_deficit_in_reference',max(d.deficit_in_reference),'max_deficit_in_variant',max(d.deficit_in_variant), ...
  'n_field_over_5pct',sum(d.field_difference>.05),'n_deficit_over_5pct',sum(d.deficit_in_reference>.05));
 end
end
writetable(struct2table(vertcat(summaries{:})),fullfile(out,'mechanical_summary.csv'));
end

function J=compute_field(q,H,T,fast)
J=zeros(5376,2);
for i=1:256:5376
 ix=i:i+255;
 stress=q*H(ix,:)';
 if fast
  J(ix,:)=double(TowerAudit.SpatialCycles.Count(stress(:)',int32(size(q,1)),int32(6)))/T;
 else
  for j=1:numel(ix)
   c=rainflow(stress(:,j)); J(ix(j),:)=[sum(c(:,1).*c(:,2).^3),sum(c(:,1).*c(:,2).^5)]/T;
  end
 end
end
end

function [A,report]=solver_map(project,metres,H)
fe=fullfile(project,'inputs','finite_element'); mesh=sprintf('%dm',metres);
tag=sprintf('%dp0m',metres);
model=jsondecode(fileread(fullfile(fe,'parameters',['paper_tower_baseline_' tag '.json'])));
F=readtable(fullfile(fe,'comparison',mesh,'element_end_forces_corrected.csv'),'TextType','string');
obs=readtable(fullfile(project,'recovery',['candidate_observations_' tag '.csv']));
members=model.original_members;
origin=readtable(fullfile(project,'recovery','candidate_observations_1p0m.csv'));
assert(isequal(obs{:,1:3},origin{:,1:3}));
[ok,midx]=ismember(obs.Member,[members.id]); assert(all(ok));
diam=reshape([members(midx).D],[],1); thick=reshape([members(midx).t],[],1);
assert(max(abs(diam-obs.Diameter_m))<1e-10);
alpha=obs.Angle_deg; area=pi/4*(diam.^2-(diam-2*thick).^2);
inertia=pi/64*(diam.^4-(diam-2*thick).^4);
y=diam/2.*cosd(alpha); z=diam/2.*sind(alpha); sgn=2*obs.End_1I_2J-3;
B=zeros(16,7); R=zeros(16,height(obs)); Rm=R;
for n=1:16
 cname=string(sprintf('CUT_ULS_%02d',n));
 lc=model.load_cases(string({model.load_cases.name})==cname);
 assert(isequal(size(lc.nodal_loads),[6,3]) && all(lc.nodal_loads(:,2)==(1:6)'));
 B(n,:)=[lc.nodal_loads(:,3)',lc.gravity(3)];
 f=F(F.Case==cname,:);
 [ok,pos]=ismember([obs.Element,obs.End_1I_2J],[f.Element,f.End],'rows');assert(all(ok)); f=f(pos,:);
 R(n,:)=(sgn.*(f.Abaqus_Fx_corrected./area-y.*f.Abaqus_Mz_corrected./inertia+z.*f.Abaqus_My_corrected./inertia)/1e6)';
 Rm(n,:)=(sgn.*(f.MATLAB_Fx./area-y.*f.MATLAB_Mz./inertia+z.*f.MATLAB_My./inertia)/1e6)';
end
scale=vecnorm(B); X=B./scale; assert(rank(X)==7);
beta=(X\R)./scale'; A=beta(1:6,:)';
betaM=(X\Rm)./scale'; C=betaM(1:6,:)';
holdout=zeros(16,1);
for n=1:16
 keep=(1:16)~=n; assert(rank(X(keep,:))==7);
 pred=X(n,:)*(X(keep,:)\R(keep,:));
 holdout(n)=max(abs(pred-R(n,:)))/max(abs(R(n,:)));
end
report=struct('mesh_m',metres,'static_cases',16,'design_rank',rank(X),'condition_scaled',cond(X), ...
 'static_abaqus_matlab_relative_Linf',max(max(abs(R-Rm),[],2)./max(abs(Rm),[],2)), ...
 'max_heldout_static_relative_Linf',max(holdout), ...
 'max_abaqus_operator_rel_column_L2',max(vecnorm(A-H)./vecnorm(H)), ...
 'max_matlab_operator_rel_column_L2',max(vecnorm(C-H)./vecnorm(H)));
disp(report);
assert(max(holdout)<1e-4 && report.max_matlab_operator_rel_column_L2<1e-4,'Static solver mismatch');
end
