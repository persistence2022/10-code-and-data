function results=run_receiver_queries(projectRoot,out)
if nargin < 2, out=fullfile(tempdir,'receiver_query_results'); end
if ~isfolder(out),mkdir(out);end
a=fullfile(projectRoot,'analysis'); mech=fullfile(a,'mechanics');
addpath(a,fullfile(a,'certificate','src'));
rng(0);tic0=tic;
disp(version); disp(which('rainflow')); assert(~isempty(which('rainflow')));
v=load(fullfile(mech,'multistation_operator_midpoint.mat'),'H');H=v.H/1e6;
A=load(fullfile(mech,'circumference','circumferential_fields.mat'),'fields','ids','models','ns','ms');
R=load(fullfile(mech,'orientation','orientation_fields.mat'),'J','angles','recordIDs','names','exponents','rotationMatrices');
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];
folds=["1.2_v12","2.4_v14","6.4_v22"];
assert(isequal(ids,A.ids,R.recordIDs)&&isequal(A.ns,[12 24 48])&&isequal(A.ms,[3 5],R.exponents));
assert(A.models(2)=="midpoint_multistation"&&R.names(2)==A.models(2)&&isequal(R.angles,[0 22.5 45]));
z=readtable(fullfile(mech,'physical_observation_geometry_5376.csv'));
assert(isequal(z.Angle_deg,repmat((0:30:330)',448,1)) && isequal(z.Member,repelem((1:224)',24)));
assert(isequal(size(H),[5376,54]));
angles=(0:47)'*7.5;X=[ones(48,1) cosd(angles) sind(angles)];
H48=zeros(448*48,54);
for s=1:448
  H48(48*(s-1)+(1:48),:)=X*(X(1:4:end,:)\H(12*(s-1)+(1:12),:));
end
nested=1:4:size(H48,1);
Herr=norm(H48(nested,:)-H,'fro')/norm(H,'fro');assert(Herr<1e-12);
H48(nested,:)=H;
Hs={H48,H*kron(eye(18),R.rotationMatrices(:,:,2)),H*kron(eye(18),R.rotationMatrices(:,:,3))};
m=[3 5];N=[12 24 48 12 12];anglesR=[0 0 0 22.5 45];
rows={}; checks={};
for ir=1:3
  id=ids(ir);fold=folds(ir);fprintf('Starting %s\n',id);
  v=load(fullfile(a,'results','evaluation','multilevel54',fold,'public_response_POD.mat'),'public');
  B=v.public.B;assert(isequal(size(B),[54 54]));
  v=load(fullfile(a,'cache','cases','evaluation','multilevel54',fold,'test',id+".mat"),'result');
  original=v.result.selected_fields{2,1}; k=original.rank;
  old=v.result.selected;
  sel=old(string(old.method)=="response_POD" & string(old.summary)=="axis",:);
  assert(height(sel)==1 && sel.rank==k && sel.m==3 && k<54);
  v=load(fullfile(a,'cache','records',id+".mat"),'q_multi','mu_multi','T');
  q=v.q_multi-v.mu_multi;
  packet=cert_encode(q,B,k,struct('T',v.T,'m',m,'joint',false));
  packet.joint.roots=zeros(0,6,2);packet.joint.budget=zeros(0,6,2);
  assert(~packet.joint.enabled && isempty(packet.joint.roots));
  clear q v
  [pred,lo,hi]=receiver(packet,B,Hs); clear packet
  fprintf('Decoded %s, k=%d, elapsed %.2fs\n',id,k,toc(tic0));
  v=load(fullfile(a,'cache','truth','multilevel54',id+".mat"),'full');J0=v.full.J;
  [~,baseP]=max(J0,[],1);
  for mm=1:2
    scale=max(J0(:,mm));
    checks{end+1}=struct('record',id,'m',m(mm),'rank',k,'operator_relative_frobenius',Herr,...
      'original_prediction_error',max(abs(pred{1}(nested,mm)-original.predJ(:,mm)))/scale,...
      'original_lower_error',max(abs(lo{1}(nested,mm)-original.lower(:,mm)))/scale,...
      'original_upper_error',max(abs(hi{1}(nested,mm)-original.upper(:,mm)))/scale,...
      'truth12_error',max(abs(A.fields{1,2,ir}(:,mm)-J0(:,mm)))/scale,...
      'truth24_error',max(abs(A.fields{2,2,ir}(1:2:end,mm)-J0(:,mm)))/scale,...
      'truth48_error',max(abs(A.fields{3,2,ir}(nested,mm)-J0(:,mm)))/scale,...
      'truth_rotation_zero_error',max(abs(R.J(:,mm,1,2,ir)-J0(:,mm)))/scale);
  end
  for iq=1:5
    n=N(iq);ang=anglesR(iq);ii=max(iq-2,1);
    if iq<=3
      ix=1:(48/n):size(H48,1);
      T=A.fields{iq,2,ir}; assert(isequal(size(T),[n*448,2]));
    else
      ix=1:5376;
      T=R.J(:,:,ii,2,ir);
    end
    P=pred{ii}(ix,:); b=cert_box_decisions(P,lo{ii}(ix,:),hi{ii}(ix,:),struct);
    sc=fatigue.score(P,b,T,0.05);
    for mm=1:2
      s=sc{mm}; assert(max(s.max_interval_violation,s.bound_violation)<=1e-8);
      assert(~s.set_violation);
      bc_cont=1-(1-s.control_bound)*cos(pi/n)^m(mm);
      p=s.selected_point;[peak,it]=max(T(:,mm)); oldp=1+(baseP(mm)-1)*n/12;
      stale=1-T(oldp,mm)/peak;
      fixed=J0(:,mm);
      if n>12
        F=reshape(fixed,12,448);
        lin=reshape(interp1((0:12)',[F;F(1,:)],(0:n-1)'*12/n,'linear'),[],1);
        trig=max(0,reshape(real(interpft(F,n,1)),[],1));
      else
        lin=fixed;trig=fixed;
      end
      [~,itri]=max(trig); [~,ilin]=max(lin);
      fixed_cont=NaN;
      if ang==0,fixed_cont=1-cos(pi/12)^m(mm);end
      rows{end+1}=struct('record',id,'rank',k,'m',m(mm),'directions',n,'rotation_deg',ang,...
        'field_error',s.field_error,'location_deficit',s.control_deficit,...
        'field_bound',s.field_bound,'location_bound',s.control_bound,...
        'continuous_location_bound',bc_cont,'pass_grid',b.accepted(mm),...
        'pass_continuous_location',bc_cont<=.05,'pass_grid_and_continuous_location',b.accepted(mm)&&bc_cont<=.05,...
        'selected_member',ceil(p/(2*n)),'true_member',ceil(it/(2*n)),...
        'selected_angle_deg',mod(p-1,n)*360/n,'true_angle_deg',mod(it-1,n)*360/n,...
        'original_point_deficit',stale,'original_grid_continuous_location_bound',fixed_cont,...
        'linear_or_unchanged_field_error',max(abs(lin-T(:,mm)))/peak,...
        'linear_or_unchanged_location_deficit',1-T(ilin,mm)/peak,...
        'fourier_or_unchanged_field_error',max(abs(trig-T(:,mm)))/peak,...
        'fourier_or_unchanged_location_deficit',1-T(itri,mm)/peak,...
        'max_interval_violation',s.max_interval_violation,'bound_violation',s.bound_violation,...
        'reported_axis_bytes_incl_basis',sel.package_bytes+sel.public_basis_amortized_bytes,...
        'reported_fixed_fields_bytes',sel.rf_field_package_bytes,'reported_full_bytes',sel.full_package_bytes);
      if iq==1 && mm==1
        assert(max(abs([s.field_error-sel.field_error,s.control_deficit-sel.control_deficit,...
                         s.field_bound-sel.field_bound,s.control_bound-sel.control_bound]))<1e-10)
      end
    end
  end
  results=struct2table([rows{:}]); validation=struct2table([checks{:}]);
  assert(max(validation{:,4:end},[],'all')<1e-10);
  writetable(validation,fullfile(out,'receiver_query_validation.csv'));
  writetable(results,fullfile(out,'receiver_queries.csv'));
end
disp(results(:,1:11));
fprintf('All nested checks and all %d field-query comparisons passed in %.2fs.\n',height(results),toc(tic0));
end

function [pred,lo,hi]=receiver(packet,B,Hs)
pred=cell(3,1);lo=pred;hi=pred;
for i=1:3
  H=Hs{i};d=cert_decode(packet,struct('H',H,'B',B,'G',H*B),...
        struct('chunk_size',128,'numerical_budget',true,'tau',.05,'field_tolerance',.05,'control_tolerance',.05));
  pred{i}=d.predJ;lo{i}=d.axis.lower;hi{i}=d.axis.upper;
end
end
