function build_multistation_recovery(projectRoot)
if nargin==0, projectRoot=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
out=fileparts(mfilename('fullpath')); maxNumCompThreads(1); total=tic;
diary(fullfile(out,'multistation_matlab.log')); cc=onCleanup(@()diary('off'));
source=fullfile(projectRoot,'inputs','finite_element','matlab','results','paper_tower_baseline_1p0m','whole_tower_result.mat');
z=[0 11.5 23 34.5 46 57.5 69 80.5 87.5]; fractions=[.25 .5 .75]; labels=["quarter","midpoint","three_quarter"];
cfg=struct('version','multistation_schema','frozen_before_results',true,'actual_matlab',version,'target','R2024b', ...
 'source_model_sha256',hashfile(source),'code_sha256',hashfile(mfilename('fullpath')+".m"), ...
 'station_heights_m',z,'application_fractions',fractions,'primary_distribution','midpoint', ...
 'wrench_distribution','minimum sum of squared nodal translation forces on four leg nodes at a common available plane nearest target', ...
 'candidate_scope','section-consistent linear static recovery from dynamic sectional-resultant histories', ...
 'physical_interpretation','segment effective actions, not separately identified external forces or inertia', ...
 'coordinate_alignment','nacelle x and y parallel to FE X and Y', ...
 'numerical_acceptance','max unit-normalized cut identity error <1e-6; single-interface embedding relative error <1e-6', ...
 'probe_records',{{'DLC12d0v12s1','DLC24Ad0v14s1','DLC64d0v22s1'}}, ...
 'probe_status','pre-existing metadata pilot records; exploratory comparison, not independent test', ...
 'exponents',[3 5],'points',5376);
writejson(fullfile(out,'multistation_design_before_results.json'),cfg);
s=load(source,'result');r=s.result;m=r.Model; n=numel(m.nodes); ids=[m.nodes.id]; xyz=reshape([m.nodes.xyz],3,[])';
ti=find(ids==m.observation_nodes.transition_top);assert(abs(xyz(ti,3)-z(end))<1e-10);
legElements=find(string({m.elements.component})=="lattice_leg");
legIDs=unique([[m.elements(legElements).n1] [m.elements(legElements).n2]]); legNodes=find(ismember(ids,legIDs));
levels=unique(round(xyz(legNodes,3),9));
Kr=r.C'*r.K*r.C; dd=1./sqrt(full(diag(Kr))); S=spdiags(dd,0,numel(dd),numel(dd));[L,flag]=chol(S*Kr*S);assert(flag==0);
embed=zeros(54,6);for iz=1:9,embed((iz-1)*6+(1:6),:)=T(z(end)-z(iz));end
Hsingle=readmatrix(fullfile(projectRoot,'recovery','candidate_nominal_H_1p0m.csv'));
Hset=cell(3,1); reports=cell(3,1); placementRows=cell(24,1); nr=0;
members=m.original_members;members=members(startsWith(string({members.component}),'lattice'));
for variant=1:3
 ts=tic; loads=zeros(size(r.K,1),54);loads(6*(ti-1)+(1:6),49:54)=eye(6);
 for j=1:8
  target=z(j)+fractions(variant)*(z(j+1)-z(j)); cand=levels(levels>z(j)+1e-8 & levels<z(j+1)-1e-8);
  [~,ii]=min(abs(cand-target)); plane=cand(ii); nd=legNodes(abs(xyz(legNodes,3)-plane)<1e-8);assert(numel(nd)==4);
  O=[0;0;plane]; A=zeros(6,12);
  for nn=1:4, ix=(nn-1)*3+(1:3);A(:,ix)=[eye(3);skew(xyz(nd(nn),:)'-O)];end
  assert(rank(A)==6); P=A'/(A*A');assert(norm(A*P-eye(6),'fro')<1e-12);
  distribution=P*T(z(j)-plane);
  columns=(j-1)*6+(1:6); next=j*6+(1:6);
  for nn=1:4
   rr=6*(nd(nn)-1)+(1:3);pp=(nn-1)*3+(1:3);
   loads(rr,columns)=loads(rr,columns)+distribution(pp,:);
   loads(rr,next)=loads(rr,next)-distribution(pp,:)*T(z(j+1)-z(j));
  end
  nr=nr+1;placementRows{nr}=struct('variant',labels(variant),'segment',j,'lower_station_m',z(j),'upper_station_m',z(j+1), ...
   'target_fraction',fractions(variant),'target_height_m',target,'actual_plane_height_m',plane, ...
   'node_1',ids(nd(1)),'node_2',ids(nd(2)),'node_3',ids(nd(3)),'node_4',ids(nd(4)), ...
   'wrench_distribution_identity_error',norm(A*P-eye(6),'fro'));
 end
 Fr=r.C'*loads;Q=S*(L\(L'\(S*Fr)));
 for it=1:3,Q=Q+S*(L\(L'\(S*(Fr-Kr*Q))));end
 U=r.C*Q;f=cell(numel(m.elements),1);
 for e=1:numel(f),ca=r.ElementCache{e};f{e}=ca.K*(ca.B*U(ca.Dofs,:));end
 cut=zeros(54);cut(49:54,49:54)=eye(6);
 for iz=1:8
  O=[0;0;z(iz)];cutrow=(iz-1)*6+(1:6);
  for e=1:numel(m.elements)
   ca=r.ElementCache{e};a=ca.Nodes(1);b=ca.Nodes(2);za=xyz(a,3);zb=xyz(b,3);
   if min(za,zb)<=z(iz)+1e-10 && max(za,zb)>z(iz)+1e-10
    if za<zb,nd=a;idx=1:6;else,nd=b;idx=7:12;end
    F=-ca.R'*f{e}(idx(1:3),:);M=-ca.R'*f{e}(idx(4:6),:);
    cut(cutrow,:)=cut(cutrow,:)+[F;M+skew(xyz(nd,:)'-O)*F];
   end
  end
 end
 H=zeros(5376,54);row=0;
 for ip=1:numel(members)
  p=members(ip); inds=find([m.elements.parent]==p.id);
  es=[inds([m.elements(inds).n1]==p.n1),inds([m.elements(inds).n2]==p.n2)];
  for en=1:2
   e=es(en);ca=r.ElementCache{e};ep=f{e}((en-1)*6+(1:6),:);sgn=2*en-3;
   for ia=0:11
    y=ca.Sec.D/2*cosd(ia*30);zz=ca.Sec.D/2*sind(ia*30);row=row+1;
    H(row,:)=sgn*(ep(1,:)/ca.Sec.A-y*ep(6,:)/ca.Sec.Iz+zz*ep(5,:)/ca.Sec.Iy);
   end
  end
 end
 cutError=max(abs(cut-eye(54)),[],'all');
 embeddingError=norm(H*embed-Hsingle,'fro')/norm(Hsingle,'fro');
 equationError=norm(Kr*Q-Fr,'fro')/norm(Fr,'fro');
 assert(cutError<1e-6 && embeddingError<1e-6,'Section consistency or embedding criterion failed.');
 reports{variant}=struct('variant',labels(variant),'H_shape',size(H),'H_rank',rank(H), ...
  'max_section_identity_absolute_unit_coefficient_error',cutError,'single_interface_embedding_relative_error',embeddingError, ...
  'equation_relative_residual',equationError,'elapsed_seconds',toc(ts));
 Hset{variant}=H;
 save(fullfile(out,"multistation_operator_"+labels(variant)+".mat"),'H','cut','embed','cfg','loads','-v7.3');
 fprintf('MULTISTATION %s: cut %.3g; embedding %.3g; %.2fs\n',labels(variant),cutError,embeddingError,toc(ts));
end
writetable(struct2table([placementRows{:}]),fullfile(out,'multistation_load_placement.csv'));
writejson(fullfile(out,'multistation_operator_verification.json'),[reports{:}]);
examples=load(fullfile(out,'source_response_examples.mat'),'sourceExamples'); examples=examples.sourceExamples;
rowCells=cell(0,1); fieldCells=cell(3,1);rr=0;
for ir=1:numel(examples)
 ex=examples(ir);N=numel(ex.time_s);duration=ex.time_s(end)-ex.time_s(1);q=reshape(ex.q_all_stations,N,54);q=q-mean(q,1);
 J=zeros(5376,2,4);rmsField=zeros(5376,4);
 for variant=0:3
  if variant==0,H=Hsingle/1e6; qq=q(:,49:54); else,H=Hset{variant}/1e6;qq=q;end
  for a=1:128:5376
   ix=a:min(a+127,5376); stress=qq*H(ix,:)';rmsField(ix,variant+1)=sqrt(mean(stress.^2,1));
   for k=1:numel(ix), cyc=rainflow(stress(:,k));J(ix(k),1,variant+1)=sum(cyc(:,1).*cyc(:,2).^3)/duration;J(ix(k),2,variant+1)=sum(cyc(:,1).*cyc(:,2).^5)/duration;end
  end
 end
 for mm=1:2
  exponents=[3 5]; reference=J(:,mm,3); peak=max(reference);[~,p]=max(reference);
  for variant=0:3
   names=["single_interface",labels]; value=J(:,mm,variant+1);[~,pp]=max(value);
   rr=rr+1;rowCells{rr}=struct('record_id',ex.record_id,'m',exponents(mm),'recovery',names(variant+1), ...
    'reference_recovery','midpoint_multistation','relative_Linf_field_change',max(abs(value-reference))/peak, ...
    'relative_peak_change',max(value)/peak-1,'control_deficit_in_midpoint_field',1-reference(pp)/peak, ...
    'selected_point',pp,'midpoint_control_point',p,'peak_range_moment',max(value), ...
    'stress_RMS_field_relative_change',norm(rmsField(:,variant+1)-rmsField(:,3))/norm(rmsField(:,3)));
  end
 end
 fieldCells{ir}=struct('record_id',ex.record_id,'J',J,'rmsField',rmsField);
 fprintf('MULTISTATION PROBE %s complete; total %.2fs\n',ex.record_id,toc(total));
end
writetable(struct2table([rowCells{:}]),fullfile(out,'multistation_probe_metrics.csv'));
fields=[fieldCells{:}];save(fullfile(out,'multistation_probe_fields.mat'),'fields','cfg','-v7.3');
run=struct('status','EXECUTED','actual_matlab',version,'variants',3,'rhs_per_variant',54,'probe_records',numel(examples), ...
 'points_per_record',5376,'metric_rows',rr,'elapsed_seconds',toc(total),'interpretation','The same observed section resultants are distributed by three specified static within-segment models.');
writejson(fullfile(out,'multistation_run_summary.json'),run);disp(run);
end
function A=T(h),A=[eye(3),zeros(3);skew([0;0;h]),eye(3)];end
function A=skew(v),A=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0];end
function writejson(path,s),fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);end
function digest=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));hasher=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,8*1024*1024,'*uint8');hasher.update(typecast(b,'int8'));end
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end
