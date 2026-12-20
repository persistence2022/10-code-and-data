function run_circumferential_sampling(projectRoot)
out=fileparts(mfilename('fullpath'));branch=fileparts(out);stage=fileparts(branch);
if nargin<1,projectRoot=fileparts(stage);end
maxNumCompThreads(1);began=tic;diary(fullfile(out,'circumferential_matlab.log'));clean=onCleanup(@()diary('off'));
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];models=["single_interface","midpoint_multistation"];
ns=[12 24 48];ms=[3 5];P=5376;sections=448;members=224;
paths=[string(fullfile(projectRoot,'recovery','candidate_nominal_H_1p0m.csv')), ...
 string(fullfile(branch,'multistation_operator_midpoint.mat')),string(fullfile(branch,'source_response_examples.mat'))];
cfg=struct('registered_at_local',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
 'analysis_status','FOLLOWUP_ENGINEERING_DISCRETIZATION_DIAGNOSTIC', ...
 'original_three_probe_results_previously_read',true,'new_circumferential_results_previously_read',false, ...
 'record_ids',ids,'models',models,'circumferential_samples',ns,'exponents',ms, ...
 'primary_axes','Nacelle x parallel to FE X and nacelle y parallel to FE Y', ...
 'operator_formula','H(theta)=A+B*cos(theta)+C*sin(theta), fitted separately at each member end', ...
 'formal_5376_domain_unchanged',true,'formal_operators_and_truth_caches_modified',false, ...
 'metrics','Nested-point reproduction; global and member maxima; controller and angle; discrete refinement changes; antipodal-grid continuous upper bound', ...
 'refinement_diagnostic_reference','24-to-48 global peak and maximum member-field change <=1 percent; report continuous upper gap separately; no automatic 96 if discrete changes have stabilized', ...
 'continuous_bound_status','Independent theoretical review by certificate branch; computed conditional upper bound kept distinct from actual sampled maxima', ...
 'continuous_root_bound','Rcont <= sec(pi/n)*M_n, per member end, even uniform antipodal grid', ...
 'universal_J_ratio_bound','sec(pi/n)^m', ...
 'actual_runtime',version,'code_sha256',hashfile(mfilename('fullpath')+".m"), ...
 'input_sha256',[string(hashfile(paths(1))),string(hashfile(paths(2))),string(hashfile(paths(3)))]);
assert(~isfile(fullfile(out,'circumferential_run_summary.json')),'Preserve the executed diagnostic version.');
writejson(fullfile(out,'circumferential_design_followup.json'),cfg);
H0=cell(2,1);H0{1}=readmatrix(paths(1))/1e6;v=load(paths(2),'H');H0{2}=v.H/1e6;
v=load(paths(3),'sourceExamples');examples=v.sourceExamples;
old=load(fullfile(branch,'multistation_probe_fields.mat'),'fields');
obs=readtable(fullfile(projectRoot,'recovery','candidate_observations_1p0m.csv'));
assert(height(obs)==P&&all(obs.Member==repelem((1:members)',24)));
assert(all(obs.Angle_deg==repmat((0:30:330)',sections,1)));
Hn=cell(2,3);operatorChecks=cell(2,1);
X=[ones(12,1),cosd((0:30:330)'),sind((0:30:330)')];
for im=1:2
 H=H0{im};D=size(H,2);coeff=zeros(3,D,sections);
 for s=1:sections,ix=(s-1)*12+(1:12);coeff(:,:,s)=X\H(ix,:);end
 for in=1:3
  n=ns(in);Y=[ones(n,1),cosd((0:n-1)'*360/n),sind((0:n-1)'*360/n)];Hn{im,in}=zeros(sections*n,D);
  for s=1:sections,Hn{im,in}((s-1)*n+(1:n),:)=Y*coeff(:,:,s);end
 end
 errors=zeros(1,3);for in=1:3,n=ns(in);ix=reshape((0:sections-1)*n+(1:n/12:n)',[],1);errors(in)=norm(Hn{im,in}(ix,:)-H,'fro')/norm(H,'fro');end
 assert(max(errors)<1e-12);
 operatorChecks{im}=struct('model',models(im),'reconstruction_and_nested_12_point_relative_H_error',errors,'original_H_rows',P,'new_H_rows',sections*ns);
end
fields=cell(3,2,3);sampleRoots=cell(3,2,3);
reproductionRows=cell(6,1);rr=0;
for ir=1:3
 ex=examples(strcmp(string({examples.record_id}),ids(ir)));N=numel(ex.time_s);T=ex.time_s(end)-ex.time_s(1);
 q=reshape(ex.q_all_stations,N,54);q=q-mean(q,1);
 for im=1:2
  if im==1,qq=q(:,49:54);else,qq=q;end
  prior=old.fields(strcmp(string({old.fields.record_id}),ids(ir)));if im==1,previous=prior.J(:,:,1);else,previous=prior.J(:,:,3);end
  for in=1:3
   roots=calculate_roots(qq,Hn{im,in},ms);J=roots.^ms/T;
   fields{in,im,ir}=J;sampleRoots{in,im,ir}=roots;
   if in==1,base=J;else,n=ns(in);ix=reshape((0:sections-1)*n+(1:n/12:n)',[],1);nested=J(ix,:);assert(max(max(abs(nested-base),[],1)./max(base,[],1))<1e-10);end
   fprintf('CIRCUMFERENCE %s / %s / n=%d complete %.2fs\n',ids(ir),models(im),ns(in),toc(began));
  end
  rr=rr+1;err=max(abs(base-previous),[],1)./max(previous,[],1);
  assert(max(err)<1e-10);reproductionRows{rr}=struct('record_id',ids(ir),'model',models(im),'m3_relative_difference',err(1),'m5_relative_difference',err(2));
 end
end
endRows=cell(sections*3*2*3*2,1);memberRows=cell(members*3*2*3*2,1);metricRows=cell(3*2*3*2,1);er=0;mr=0;gr=0;
for ir=1:3
 ex=examples(strcmp(string({examples.record_id}),ids(ir)));T=ex.time_s(end)-ex.time_s(1);
 for im=1:2,for in=1:3,for mm=1:2
  n=ns(in);m=ms(mm);J=fields{in,im,ir}(:,mm);R=sampleRoots{in,im,ir}(:,mm);
  base=fields{1,im,ir}(:,mm);[p12,k12]=max(base);[peak,k]=max(J);
  endMax=max(reshape(J,n,sections),[],1)';endRoot=max(reshape(R,n,sections),[],1)';
  factor=1/cos(pi/n);upperRoot=factor*endRoot;upperJ=upperRoot.^m/T;
  memberMax=max(reshape(endMax,2,members),[],1)';memberUpper=max(reshape(upperJ,2,members),[],1)';
  baseMember=max(reshape(base,24,members),[],1)';
  if in==1,previousMember=memberMax;previousPeak=peak;else,previousField=fields{in-1,im,ir}(:,mm);previousPeak=max(previousField);previousMember=max(reshape(previousField,ns(in-1)*2,members),[],1)';end
  assert(all(memberMax>=previousMember-1e-10*peak));
  memberID=ceil(k/(2*n));endID=mod(ceil(k/n)-1,2)+1;theta=mod(k-1,n)*360/n;
  indices12=reshape((0:sections-1)*n+(1:n/12:n)',[],1);nestedError=max(abs(J(indices12)-base))/p12;
  gr=gr+1;metricRows{gr}=struct('record_id',ids(ir),'model',models(im),'m',m,'n_circumference',n, ...
   'field_points',numel(J),'peak_rate',peak,'peak_ratio_to_12',peak/p12,'peak_increase_from_previous_fraction',peak/previousPeak-1, ...
   'maximum_member_field_change_from_12_fraction',max(abs(memberMax-baseMember))/peak, ...
   'maximum_member_field_change_from_previous_fraction',max(abs(memberMax-previousMember))/peak, ...
   'selected_member',memberID,'selected_end',endID,'selected_angle_deg',theta,'selected_point_current_domain',k, ...
   'baseline_selected_member',ceil(k12/24),'baseline_selected_end',mod(ceil(k12/12)-1,2)+1,'baseline_selected_angle_deg',mod(k12-1,12)*30, ...
   'nested_12_point_maximum_relative_difference',nestedError, ...
   'continuous_global_upper_rate',max(upperJ),'continuous_global_upper_to_sampled_peak_ratio',max(upperJ)/peak, ...
   'universal_continuous_to_sampled_ratio_bound',factor^m);
  for s=1:sections
   er=er+1;endRows{er}=struct('record_id',ids(ir),'model',models(im),'m',m,'n_circumference',n, ...
    'member',ceil(s/2),'end_id',mod(s-1,2)+1,'duration_s',T,'sampled_maximum_root',endRoot(s), ...
    'sampled_maximum_rate',endMax(s), ...
    'continuous_upper_root',upperRoot(s),'continuous_upper_rate',upperJ(s), ...
    'continuous_upper_to_sampled_ratio',upperJ(s)/max(endMax(s),realmin));
  end
  for member=1:members
   mr=mr+1;memberRows{mr}=struct('record_id',ids(ir),'model',models(im),'m',m,'n_circumference',n, ...
    'member',member,'sampled_member_maximum',memberMax(member),'maximum_normalized_by_global_peak',memberMax(member)/peak, ...
    'change_from_12_normalized_by_current_global_peak',(memberMax(member)-baseMember(member))/peak, ...
    'change_from_previous_normalized_by_current_global_peak',(memberMax(member)-previousMember(member))/peak, ...
    'continuous_member_upper_rate',memberUpper(member));
  end
 end,end,end
end
metrics=struct2table([metricRows{:}]);writetable(metrics,fullfile(out,'circumferential_global_metrics.csv'));
writetable(struct2table([endRows{:}]),fullfile(out,'circumferential_end_root_bounds.csv'));
writetable(struct2table([memberRows{:}]),fullfile(out,'circumferential_member_fields.csv'));
writetable(struct2table([reproductionRows{:}]),fullfile(out,'circumferential_probe_reproduction.csv'));
writejson(fullfile(out,'circumferential_operator_verification.json'),[operatorChecks{:}]);
save(fullfile(out,'circumferential_fields.mat'),'fields','sampleRoots','ids','models','ns','ms','cfg','-v7');
writejson(fullfile(out,'circumferential_run_summary.json'),struct('status','EXECUTED','actual_matlab',version,'elapsed_seconds',toc(began), ...
 'records',3,'models',2,'exponents',ms,'angular_grids',ns,'full_field_sizes',sections*ns, ...
 'global_metric_rows',height(metrics),'member_metric_rows',mr,'end_bound_rows',er, ...
 'formal_5376_domain_unchanged',true,'continuous_upper_bound_independently_reviewed',false, ...
 'refinement_reference_1percent_global_peak',all(metrics.peak_increase_from_previous_fraction(metrics.n_circumference==48)<=.01), ...
 'refinement_reference_1percent_member_field',all(metrics.maximum_member_field_change_from_previous_fraction(metrics.n_circumference==48)<=.01)));
end
function roots=calculate_roots(q,H,ms)
P=size(H,1);roots=zeros(P,2);
for a=1:128:P
 ix=a:min(a+127,P);stress=q*H(ix,:)';
 for k=1:numel(ix),cycles=rainflow(stress(:,k));for mm=1:2,roots(ix(k),mm)=sum(cycles(:,1).*cycles(:,2).^ms(mm))^(1/ms(mm));end,end
end
end
function writejson(path,s),fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);end
function digest=hashfile(path)
fid=fopen(path,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));hasher=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid),b=fread(fid,8*1024*1024,'*uint8');hasher.update(typecast(b,'int8'));end
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
end
