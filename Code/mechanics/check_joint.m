function check_joint(data,fast)
if nargin<1 || isempty(data), data=fileparts(fileparts(mfilename('fullpath'))); end
if nargin<2, fast=false; end
out=fileparts(mfilename('fullpath')); project=fullfile(data,'project');
if fast, NET.addAssembly(fullfile(out,'SpatialCycles.dll')); end
fe=fullfile(project,'inputs','finite_element','matlab','results','paper_tower_baseline_1p0m');
mech=fullfile(project,'analysis','mechanics');
M=readtable(fullfile(mech,'archive_aggregation','aggregation_manifest.csv'),'TextType','string');
M=M(M.local_seed==1 & M.validation_block~="diagnostic",:);
assert(height(M)==56 && numel(unique(M.validation_block))==17);
obs=readtable(fullfile(project,'recovery','candidate_observations_1p0m.csv'));
member=obs.Member;
f=load(fullfile(fe,'whole_tower_result.mat'),'result'); r=f.result;
l=load(fullfile(mech,'multistation_operator_midpoint.mat'),'loads','H');
raw=readtable(fullfile(mech,'equivalent_load_triplets_midpoint.csv'));
L=sparse(raw.DOF,raw.Input,raw.Value,size(r.K,1),54);
assert(norm(L-l.loads,'fro')<1e-11); L=l.loads;
K=r.K; C=r.C; CR=C;
F=sparse(168,size(K,1)); ks=zeros(168,1); j=0;
members=r.Model.original_members;
for e=1:numel(r.ElementCache)
 a=r.ElementCache{e}; if isempty(a.Release),continue;end
 assert(isequal(double(a.Release),11),'Expected release about local y at the J end');
 j=j+1; parent=members([members.id]==r.Model.elements(e).parent);
 i=a.Dofs(15); node=a.Dofs(10:12);
 F(j,i)=1; F(j,node)=-a.R(2,:);
 ks(j)=4*a.Sec.E*a.Sec.Iy/parent.length;
 CR(i,:)=a.R(2,:)*C(node,:);
end
assert(j==168);
CR=CR(:,any(CR,1)); assert(size(CR,2)==size(C,2)-168 && norm(F*CR,'fro')<1e-12);
variants=["Released","Spring4EIoverL","Rigid"]; Hs=cell(3,1); solver=cell(3,1);
for v=1:3
 Kv=K; Cv=C;
 if v==2, Kv=K+F'*spdiags(ks,0,j,j)*F; elseif v==3, Cv=CR; end
 R=Cv'*Kv*Cv; b=Cv'*L; D=spdiags(1./sqrt(diag(R)),0,size(R,1),size(R,2));
 [B,flag]=chol(D*R*D); assert(flag==0);
 U=D*(B\(B'\(D*b)));
 for n=1:3,U=U+D*(B\(B'\(D*(b-R*U))));end
 resid=norm(R*U-b,'fro')/norm(b,'fro'); assert(resid<1e-6);
 dispU=Cv*U; H=zeros(height(obs),54);
 for k=1:12:height(obs)
  a=r.ElementCache{obs.Element(k)}; g=a.K*(a.B*dispU(a.Dofs,:));
  nd=obs.End_1I_2J(k); g=g((nd-1)*6+(1:6),:);
  ix=k:k+11; y=a.Sec.D/2*cosd(obs.Angle_deg(ix)); z=a.Sec.D/2*sind(obs.Angle_deg(ix));
  H(ix,:)=(2*nd-3)*(g(1,:)/a.Sec.A-y*g(6,:)/a.Sec.Iz+z*g(5,:)/a.Sec.Iy);
 end
 change=norm(H-l.H,'fro')/norm(l.H,'fro');
 if v==1,assert(change<1e-8);end
 Hs{v}=H/1e6;
 solver{v}=struct('variant',variants(v),'joints',j,'equation_relative_residual',resid, ...
 'relative_map_difference',change,'rank',rank(H),'min_reference_spring_Nm_per_rad',min(ks), ...
 'max_reference_spring_Nm_per_rad',max(ks));
 disp(solver{v});
end
writetable(struct2table(vertcat(solver{:})),fullfile(out,'joint_solver.csv'));
allrows=cell(height(M),1); start=tic; legs=ismember(member,[members(string({members.component})=="lattice_leg").id]);
for n=1:height(M)
 id=M.record_id(n);
 src=load(fullfile(project,'analysis','cache','records',id+".mat"),'q_multi','mu_multi','T','record_sha256');
 truth=load(fullfile(project,'analysis','cache','truth','multilevel54',id+".mat"),'full');
 assert(strcmpi(src.record_sha256,M.matrix_sha256(n)) && strcmpi(truth.full.source_sha256,M.matrix_sha256(n)));
 q=src.q_multi-src.mu_multi; cases=cell(2,2);
 for v=2:3
  J=compute_field(q,Hs{v},src.T,fast);
  for k=1:2
   x=J(:,k); b=truth.full.J(:,k); [p,ib]=max(b); [a,ix]=max(x);
   [err,iy]=max(abs(x-b));
   cases{v-1,k}=struct('record_id',id,'block',M.validation_block(n),'m',2*k+1, ...
   'variant',variants(v),'field_difference',err/p,'peak_bias',a/p-1,'max_change_member',member(iy), ...
   'controller_change',double(member(ib)~=member(ix)),'point_change',double(ib~=ix), ...
   'ref_member',member(ib),'variant_member',member(ix),'ref_point',ib,'variant_point',ix, ...
   'deficit_in_reference',1-b(ix)/p,'deficit_in_variant',1-x(ib)/a, ...
   'leg_field_difference',max(abs(x(legs)-b(legs)))/p, ...
   'other_field_difference',max(abs(x(~legs)-b(~legs)))/p);
  end
 end
 allrows{n}=struct2table(vertcat(cases{:}));
 if n==1 || mod(n,8)==0 || n==height(M)
  fprintf('Completed %d/%d records in %.1f seconds\n',n,height(M),toc(start));
  writetable(vertcat(allrows{1:n}),fullfile(out,'joint_contrasts.csv'));
 end
end
D=vertcat(allrows{:}); summaries=cell(2,2);
for v=2:3
 for k=1:2
  d=D(D.variant==variants(v)&D.m==2*k+1,:);
  [largest,ix]=max(d.field_difference);
  summaries{v-1,k}=struct('variant',variants(v),'m',2*k+1,'records',height(d), ...
  'median_field_difference',median(d.field_difference),'max_field_difference',largest, ...
  'largest_difference_record',d.record_id(ix),'max_abs_peak_bias',max(abs(d.peak_bias)), ...
  'changed_members',sum(d.controller_change),'changed_points',sum(d.point_change), ...
  'max_deficit_in_reference',max(d.deficit_in_reference),'max_deficit_in_variant',max(d.deficit_in_variant), ...
  'n_field_over_5pct',sum(d.field_difference>.05),'n_deficit_over_5pct',sum(d.deficit_in_reference>.05));
 end
end
writetable(struct2table(vertcat(summaries{:})),fullfile(out,'joint_summary.csv'));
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
