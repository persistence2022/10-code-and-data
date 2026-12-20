function run_orientation_sensitivity(projectRoot)
out=fileparts(mfilename('fullpath'));branch=fileparts(out);
if nargin==0,projectRoot=fileparts(fileparts(branch));end
maxNumCompThreads(1);started=tic;diary(fullfile(out,'orientation_matlab.log'));cleanup=onCleanup(@()diary('off'));
Hpath=fullfile(projectRoot,'recovery','candidate_nominal_H_1p0m.csv');
Mpath=fullfile(branch,'multistation_operator_midpoint.mat');Epath=fullfile(branch,'source_response_examples.mat');
Opath=fullfile(projectRoot,'recovery','candidate_observations_1p0m.csv');
angles=[0 22.5 45];exponents=[3 5];recordIDs=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];
cfg=struct('version','orientation_schema','design_frozen_before_results',true,'angles_deg',angles, ...
 'selected_records',recordIDs,'selection','three existing metadata-selected exploratory records', ...
 'coordinate_transform','active Rz(alpha) from nacelle to fixed FE axes; F_FE=Rz F_N; M_FE=Rz M_N', ...
 'all_stations_same_rotation',true,'reference_points','unchanged station-axis origins; no moment translation', ...
 'angle_label_d_used_as_rotation',false,'baseline_angle_deg',0, ...
 'recovery_operators',{{'single_interface','midpoint_multistation'}}, ...
 'exponents',exponents,'stress_units','MPa','rainflow','MATLAB rainflow, all residual half cycles retained', ...
 'centering','each channel centered within the complete record before rotation', ...
 'metrics','normalized Linf field difference; peak ratio; controlling point/member; baseline point deficit in rotated field', ...
 'population_scope','three-record model configuration sensitivity; no population extrapolation', ...
 'actual_runtime',version,'target_runtime','MATLAB R2024b', ...
 'Hsingle_sha256',hashfile(Hpath),'Hmulti_mat_sha256',hashfile(Mpath), ...
 'source_examples_sha256',hashfile(Epath),'observation_table_sha256',hashfile(Opath), ...
 'code_sha256',hashfile(mfilename('fullpath')+".m"));
writejson(fullfile(out,'orientation_design_before_results.json'),cfg);
Hsingle=readmatrix(Hpath)/1e6;v=load(Mpath,'H');Hmulti=v.H/1e6;
v=load(Epath,'sourceExamples');examples=v.sourceExamples;obs=readtable(Opath);
assert(size(Hsingle,1)==5376 && size(Hmulti,1)==5376 && height(obs)==5376);
J=zeros(5376,2,3,2,3);stressRMS=zeros(5376,3,2,3);numerical=cell(3,1);rotationMatrices=zeros(3,3,3);
for ia=1:3
 alpha=angles(ia);R=[cosd(alpha) -sind(alpha) 0;sind(alpha) cosd(alpha) 0;0 0 1];rotationMatrices(:,:,ia)=R;
 C=blkdiag(R,R);T=blkdiag(C,C,C,C,C,C,C,C,C);
 numerical{ia}=struct('angle_deg',alpha,'orthogonality_error',norm(R'*R-eye(3),'fro'), ...
  'determinant',det(R),'z_axis_preserved',norm(R*[0;0;1]-[0;0;1]), ...
  'transport_commutation_error',norm(C*transport(87.5)-transport(87.5)*C,'fro'));
 assert(norm(R'*R-eye(3),'fro')<1e-12 && abs(det(R)-1)<1e-12);
 for ir=1:3
  ex=examples(strcmp(string({examples.record_id}),recordIDs(ir)));N=numel(ex.time_s);duration=ex.time_s(end)-ex.time_s(1);
  q=reshape(ex.q_all_stations,N,54);q=q-mean(q,1);qr=q*T';
  for recovery=1:2
   if recovery==1,qq=qr(:,49:54);H=Hsingle;else,qq=qr;H=Hmulti;end
   for a=1:128:5376
    ix=a:min(a+127,5376);stress=qq*H(ix,:)';stressRMS(ix,ia,recovery,ir)=sqrt(mean(stress.^2,1));
    for k=1:numel(ix)
     cycles=rainflow(stress(:,k));
     J(ix(k),1,ia,recovery,ir)=sum(cycles(:,1).*cycles(:,2).^3)/duration;
     J(ix(k),2,ia,recovery,ir)=sum(cycles(:,1).*cycles(:,2).^5)/duration;
    end
   end
  end
  fprintf('ORIENTATION %.1f deg / %s complete; elapsed %.2fs\n',alpha,recordIDs(ir),toc(started));
 end
end
rows=cell(36,1);rr=0;names=["single_interface","midpoint_multistation"];
for ir=1:3,for recovery=1:2,for ia=1:3,for mm=1:2
 base=J(:,mm,1,recovery,ir);value=J(:,mm,ia,recovery,ir);[basePeak,p0]=max(base);[peak,p]=max(value);
 rr=rr+1;rows{rr}=struct('record_id',recordIDs(ir),'recovery',names(recovery),'angle_deg',angles(ia),'m',exponents(mm), ...
  'relative_Linf_field_change',max(abs(value-base))/basePeak,'peak_ratio_to_0deg',peak/basePeak, ...
  'peak_range_moment',peak,'baseline_peak_range_moment',basePeak, ...
  'selected_point',p,'selected_member',obs.Member(p),'selected_end',obs.End_1I_2J(p),'selected_circumference_deg',obs.Angle_deg(p), ...
  'baseline_selected_point',p0,'baseline_selected_member',obs.Member(p0),'baseline_selected_end',obs.End_1I_2J(p0), ...
  'baseline_selected_circumference_deg',obs.Angle_deg(p0),'same_control_point',p==p0,'same_control_member',obs.Member(p)==obs.Member(p0), ...
  'baseline_point_deficit_in_rotated_field',1-value(p0)/peak, ...
  'stress_RMS_field_relative_change',norm(stressRMS(:,ia,recovery,ir)-stressRMS(:,1,recovery,ir))/norm(stressRMS(:,1,recovery,ir)));
end,end,end,end
metrics=struct2table([rows{:}]);writetable(metrics,fullfile(out,'orientation_metrics.csv'));
save(fullfile(out,'orientation_fields.mat'),'J','stressRMS','rotationMatrices','angles','recordIDs','exponents','names','obs','cfg','-v7.3');
writejson(fullfile(out,'orientation_rotation_validation.json'),[numerical{:}]);
previous=load(fullfile(branch,'multistation_probe_fields.mat'),'fields');checks=cell(3,1);
for ir=1:3
 p=previous.fields(strcmp(string({previous.fields.record_id}),recordIDs(ir)));err=zeros(1,2);
 err(1)=norm(reshape(J(:,:,1,1,ir),[],1)-reshape(p.J(:,:,1),[],1))/norm(reshape(p.J(:,:,1),[],1));
 err(2)=norm(reshape(J(:,:,1,2,ir),[],1)-reshape(p.J(:,:,3),[],1))/norm(reshape(p.J(:,:,3),[],1));
 checks{ir}=struct('record_id',recordIDs(ir),'single_and_multi_zero_angle_relative_J_difference',err);assert(max(err)<1e-8);
end
writejson(fullfile(out,'orientation_zero_angle_reproduction.json'),[checks{:}]);
writejson(fullfile(out,'orientation_run_summary.json'),struct('status','EXECUTED','actual_matlab',version, ...
 'record_count',3,'angles',angles,'operators',2,'points',5376,'exponents',exponents,'metric_rows',height(metrics), ...
 'elapsed_seconds',toc(started),'physical_interpretation','orientation sensitivity of declared static spatial recovery configurations'));
end
function A=transport(h),A=[eye(3),zeros(3);[0 -h 0;h 0 0;0 0 0],eye(3)];end
function writejson(path,s),fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);end
function digest=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));hasher=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,8*1024*1024,'*uint8');hasher.update(typecast(b,'int8'));end
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end
