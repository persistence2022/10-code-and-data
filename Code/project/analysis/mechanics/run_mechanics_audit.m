function run_mechanics_audit(projectRoot)
if nargin==0, projectRoot=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
out=fileparts(mfilename('fullpath')); t0=tic; maxNumCompThreads(1);
diary(fullfile(out,'matlab_mechanics.log')); cleanup=onCleanup(@()diary('off'));
raw=fullfile(projectRoot,'inputs','raw_loads');
old=fullfile(projectRoot,'recovery');
fe=fullfile(projectRoot,'inputs','finite_element');
z=[0 11.5 23 34.5 46 57.5 69 80.5 87.5];
cfg=struct('version','mechanics_schema','design_status','defined_before_new_mechanics_results', ...
 'actual_matlab',version,'target_matlab','R2024b','station_heights_m',z, ...
 'action_order',{{'Fx','Fy','Fz','Mx','My','Mz'}}, ...
 'source_units','N and Nm; verified in all 342 original lts headers', ...
 'source_role','Manufacturer-supplied Bladed sectional resultants in nacelle coordinates for the same tower', ...
 'FE_role','linear static spatial recovery under a single interface wrench; not dynamic replay', ...
 'FE_section_cut','upper action on lower domain; all moments about tower axis at actual station z', ...
 'source_vertical_transport_candidates',[1 -1], ...
 'absolute_nacelle_azimuth','not inferred from section equilibrium; identity is a declared computational alignment', ...
 'inflow_angle','d=-8/0/8 is an inflow condition, not a coordinate rotation', ...
 'primary_checks','FE cut versus analytical transport; strain versus end-force stress; all-record direct versus single-interface section response', ...
 'numerical_FE_relative_tolerance',1e-6, ...
 'metrics','channel centered normalized RMS, correlation, range-moment relative error for m=3,5; no pooling N and Nm', ...
 'interpretation','section differences are effective distributed action including external, inertia and damping terms; not identified wind loads');
writejson(fullfile(out,'mechanics_design_before_results.json'),cfg);
manifestOptions=detectImportOptions(fullfile(old,'reconstruction_manifest.csv'));
manifestOptions=setvartype(manifestOptions,{'run_id','mat_file','mat_variable','dlc','family','group_id','validation_block'},'string');
initialManifest=readtable(fullfile(old,'reconstruction_manifest.csv'),manifestOptions);files=unique(initialManifest.mat_file);
inputs=struct('path',{},'sha256',{},'bytes',{});
inputPaths=[string(fullfile(out,'run_mechanics_audit.m')); string(fullfile(old,'reconstruction_manifest.csv')); ...
 string(fullfile(old,'candidate_nominal_H_1p0m.csv')); fullfile(string(raw),files)];
for k=1:numel(inputPaths), info=dir(inputPaths(k)); inputs(k)=struct('path',char(inputPaths(k)),'sha256',hashfile(inputPaths(k)),'bytes',info.bytes); end
writejson(fullfile(out,'mechanics_input_hashes.json'),inputs);
models=["2p0m","1p0m"]; freport=cell(2,1); cutTables=cell(2,1); Hnew=[];
for im=1:2
 modelName="paper_tower_baseline_"+models(im);
 source=fullfile(fe,'matlab','results',modelName,'whole_tower_result.mat');
 s=load(source,'result'); r=s.result; model=r.Model;
 nodes=model.nodes; xyz=reshape([nodes.xyz],3,[])'; ids=double([nodes.id]);
 ni=find(ids==model.observation_nodes.transition_top); assert(abs(xyz(ni,3)-87.5)<1e-10);
 B=zeros(size(r.K,1),6); B(6*(ni-1)+(1:6),:)=eye(6);
 Kr=r.C'*r.K*r.C; Fr=r.C'*B; d=1./sqrt(full(diag(Kr))); S=spdiags(d,0,numel(d),numel(d));
 [L,flag]=chol(S*Kr*S); assert(flag==0); Q=S*(L\(L'\(S*Fr)));
 for it=1:3, Q=Q+S*(L\(L'\(S*(Fr-Kr*Q)))); end
 U=r.C*Q; f=cell(numel(model.elements),1);
 for e=1:numel(f), c=r.ElementCache{e}; f{e}=c.K*(c.B*U(c.Dofs,:)); end
 cut=zeros(6,6,9); cut(:,:,9)=eye(6); crossCount=zeros(9,1); rows=cell(9*36,1); jj=0;
 for iz=1:8
  O=[0;0;z(iz)];
  for e=1:numel(model.elements)
   c=r.ElementCache{e}; a=c.Nodes(1); b=c.Nodes(2); za=xyz(a,3); zb=xyz(b,3);
   if min(za,zb)<=z(iz)+1e-10 && max(za,zb)>z(iz)+1e-10
    if za<zb, n=a; idx=1:6; else, n=b; idx=7:12; end
    F=-c.R'*f{e}(idx(1:3),:); M=-c.R'*f{e}(idx(4:6),:);
    cut(:,:,iz)=cut(:,:,iz)+[F;M+skew(xyz(n,:)'-O)*F]; crossCount(iz)=crossCount(iz)+1;
   end
  end
 end
 err=zeros(9,6);
 for iz=1:9
  T=transport(87.5-z(iz)); err(iz,:)=sqrt(sum((cut(:,:,iz)-T).^2,1))./sqrt(sum(T.^2,1));
  for a=1:6, for b=1:6, jj=jj+1; rows{jj}=struct('model',modelName,'height_m',z(iz),'response_component',a, ...
    'input_component',b,'FE_coefficient',cut(a,b,iz),'analytical_coefficient',T(a,b),'crossing_beams',crossCount(iz)); end,end
 end
 cutTables{im}=struct2table([rows{:}]);
 members=model.original_members; members=members(startsWith(string({members.component}),'lattice'));
 H=zeros(numel(members)*24,6); Hend=H; obs=zeros(size(H,1),5); row=0;
 for ip=1:numel(members)
  p=members(ip); inds=find([model.elements.parent]==p.id);
  ei=inds([model.elements(inds).n1]==p.n1); ej=inds([model.elements(inds).n2]==p.n2);
  for en=1:2
   if en==1,e=ei;t=0;sgn=-1;else,e=ej;t=1;sgn=1;end
   c=r.ElementCache{e}; q=c.B*U(c.Dofs,:); len=c.Length;
   dh=[(-6*t+6*t^2)/len,1-4*t+3*t^2,(6*t-6*t^2)/len,-2*t+3*t^2];
   ddh=[(-6+12*t)/len^2,(-4+6*t)/len,(6-12*t)/len^2,(-2+6*t)/len];
   du=dh*q([1 13 7 14],:); dvv=ddh*q([2 6 8 12],:); dww=(ddh.*[1 -1 1 -1])*q([3 5 9 11],:);
   ep=f{e}((en-1)*6+(1:6),:);
   for ia=0:11
    y=c.Sec.D/2*cosd(ia*30); zz=c.Sec.D/2*sind(ia*30); row=row+1;
    H(row,:)=c.Sec.E*(du-y*dvv-zz*dww);
    Hend(row,:)=sgn*(ep(1,:)/c.Sec.A-y*ep(6,:)/c.Sec.Iz+zz*ep(5,:)/c.Sec.Iy);
    obs(row,:)=[p.id,en,ia*30,e,c.Sec.D];
   end
  end
 end
 endError=sqrt(sum((H-Hend).^2,1))./sqrt(sum(H.^2,1));
 oldH=readmatrix(fullfile(old,"candidate_nominal_H_"+models(im)+".csv"));
 oldError=sqrt(sum((H-oldH).^2,1))./sqrt(sum(H.^2,1));
 freport{im}=struct('model',modelName,'source_sha256',hashfile(source),'equation_residual',norm(Kr*Q-Fr,'fro')/norm(Fr,'fro'), ...
  'max_section_transport_relative_column_error',max(err,[],'all'),'section_transport_relative_error_by_height_input',err, ...
  'endforce_versus_strain_H_relative_column_error',endError,'recomputed_vs_prior_H_relative_column_error',oldError, ...
  'H_shape',size(H),'H_rank',rank(H),'crossing_beams',crossCount,'scope','static interface-only recovery; no dynamic physical validation');
 assert(max(err,[],'all')<cfg.numerical_FE_relative_tolerance && max(endError)<cfg.numerical_FE_relative_tolerance);
 if im==2, Hnew=H; save(fullfile(out,'verified_static_recovery_operator.mat'),'H','Hend','obs','cut','z','cfg','-v7.3'); end
 fprintf('FE %s cut %.3g; stress %.3g; elapsed %.2fs\n',modelName,max(err,[],'all'),max(endError),toc(t0));
 clear s r U Q f
end
writetable(vertcat(cutTables{:}),fullfile(out,'FE_section_transport_coefficients.csv'));
writejson(fullfile(out,'FE_mechanics_verification.json'),[freport{:}]);
manifest=initialManifest;assert(numel(unique(manifest.dlc))==7 && ~any(ismissing(manifest.dlc)));
components=["Fx","Fy","Fz","Mx","My","Mz"]; rows=cell(height(manifest)*9*6,1); segRows=cell(height(manifest)*8*6,1); candidates=cell(height(manifest)*8*2,1);
j=0; js=0; jc=0; recordCount=0; sourceExamples=cell(0,1); selected=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];
for file=unique(manifest.mat_file)'
 data=load(fullfile(raw,file));
 for ir=find(manifest.mat_file==file)'
  id=manifest.mat_variable(ir); A=table2array(data.(id)); assert(size(A,2)==55 && all(isfinite(A),'all'));
  X=zeros(size(A,1),6,9); Xc=X;
  for iz=1:9, off=(iz-1)*6; X(:,:,iz)=A(:,off+[5 6 7 2 3 4]); Xc(:,:,iz)=X(:,:,iz)-mean(X(:,:,iz),1); end
  top=Xc(:,:,9); duration=A(end,1)-A(1,1);
  for iz=1:9
   pred=top*transport(87.5-z(iz))';
   for c=1:6
    a=Xc(:,c,iz); b=pred(:,c); ar=rms(a); br=rms(b); cf=corrcoef(a,b);
    [actualJ3,actualJ5]=fatigue(a,duration); [predJ3,predJ5]=fatigue(b,duration);
    j=j+1; rows{j}=struct('record_id',id,'family',manifest.dlc(ir),'group_id',manifest.group_id(ir),'block',manifest.validation_block(ir), ...
     'height_m',z(iz),'component',components(c),'actual_mean',mean(X(:,c,iz)),'actual_rms',ar,'transport_rms',br, ...
     'centered_normalized_RMS_error',rms(a-b)/ar,'correlation',cf(1,2),'transport_to_actual_RMS',br/ar, ...
     'actual_J3',actualJ3,'transport_J3',predJ3,'J3_relative_error',(predJ3-actualJ3)/actualJ3, ...
     'actual_J5',actualJ5,'transport_J5',predJ5,'J5_relative_error',(predJ5-actualJ5)/actualJ5);
   end
   if iz<9
    for ss=[1 -1]
     pp=top*transport(ss*(87.5-z(iz)))'; aa=Xc(:,4:5,iz);bb=pp(:,4:5);
     jc=jc+1;candidates{jc}=struct('record_id',id,'height_m',z(iz),'vertical_transport_sign',ss, ...
      'horizontal_bending_normalized_RMS_error',norm(aa-bb,'fro')/norm(aa,'fro'));
    end
    upper=X(:,:,iz+1)*transport(z(iz+1)-z(iz))'; residual=X(:,:,iz)-upper;
    for c=1:6
     js=js+1; segRows{js}=struct('record_id',id,'family',manifest.dlc(ir),'lower_height_m',z(iz),'upper_height_m',z(iz+1), ...
      'component',components(c),'effective_segment_action_mean',mean(residual(:,c)), ...
      'effective_segment_action_centered_RMS',rms(residual(:,c)-mean(residual(:,c))), ...
      'lower_section_centered_RMS',rms(Xc(:,c,iz)));
    end
   end
  end
  if ismember(id,selected)
   ee=numel(sourceExamples)+1; sourceExamples{ee}=struct('record_id',id,'time_s',A(:,1),'q_all_stations',X, ...
    'top_only_transport_at_base',X(:,:,9)*transport(87.5)');
  end
  recordCount=recordCount+1;
  if mod(recordCount,30)==0, fprintf('RECORDS %d; elapsed %.2fs\n',recordCount,toc(t0));end
 end
 fprintf('SOURCE FILE %s complete; total %d records; elapsed %.2fs\n',file,recordCount,toc(t0));
 clear data A X Xc
end
metrics=struct2table([rows{1:j}]); segments=struct2table([segRows{1:js}]); conventions=struct2table([candidates{1:jc}]);
writetable(metrics,fullfile(out,'nine_station_record_metrics.csv'));
writetable(segments,fullfile(out,'segment_effective_actions.csv'));
writetable(conventions,fullfile(out,'vertical_transport_convention_comparison.csv'));
sourceExamples=[sourceExamples{:}]; save(fullfile(out,'source_response_examples.mat'),'sourceExamples','z','cfg','-v7.3');
summary=struct('status','EXECUTED','actual_matlab',version,'target','MATLAB R2024b','records',recordCount,'stations',9, ...
 'channels_per_station',6,'record_station_channel_rows',height(metrics),'segment_rows',height(segments), ...
 'FE_models',2,'FE_unit_solutions',12,'H_points',size(Hnew,1),'elapsed_seconds',toc(t0), ...
 'recovery_model','Linear static nominal axial and bending stress recovery from manufacturer Bladed integrated dynamic section resultants.', ...
 'orientation_convention','Nacelle x and y align with finite-element X and Y. This alignment is specified independently of vertical section balance.', ...
 'section_force_moment_reference','tower axis at labelled station; upper action on lower reference convention', ...
 'range_metric_role','Duration-normalized component range-power moments.');
writejson(fullfile(out,'mechanics_run_summary.json'),summary);disp(summary);
end
function T=transport(h), T=[eye(3),zeros(3);skew([0;0;h]),eye(3)]; end
function S=skew(v), S=[0 -v(3) v(2);v(3) 0 -v(1);-v(2) v(1) 0]; end
function [j3,j5]=fatigue(a,T)
if all(a==a(1)),j3=0;j5=0;return;end
c=rainflow(a);j3=sum(c(:,1).*c(:,2).^3)/T;j5=sum(c(:,1).*c(:,2).^5)/T;
end
function writejson(path,s)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);
end
function digest=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));hasher=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,8*1024*1024,'*uint8');hasher.update(typecast(b,'int8'));end
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end
