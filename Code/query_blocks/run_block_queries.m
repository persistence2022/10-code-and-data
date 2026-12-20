function run_block_queries(root, out, shard, nshards, fast)
if nargin<5,fast=false;end
if nargin<4,shard=1;nshards=1;end
if nargin<2,out=fullfile(root,'query_blocks');end
if ~isfolder(out),mkdir(out);end
projectRoot=fullfile(root,'project');
if fast,NET.addAssembly(fullfile(root,'mechanics','SpatialCycles.dll'));end
a=fullfile(projectRoot,'analysis');mech=fullfile(a,'mechanics');
addpath(a,fullfile(a,'certificate','src'));
v=load(fullfile(mech,'multistation_operator_midpoint.mat'),'H');H=v.H/1e6;
R=load(fullfile(mech,'orientation','orientation_fields.mat'),'angles','rotationMatrices');
assert(isequal(R.angles,[0 22.5 45]));
energy=readtable(fullfile(a,'energy_only_baseline','results','evaluation','energy_only_records.csv'),'TextType','string');
entries=energy(energy.method=="response_POD" & energy.model=="multilevel54" & endsWith(energy.record_id,"s1"),:);
entries=sortrows(entries,'record_id');
ids=entries.record_id;folds=entries.fold_id;
assert(height(entries)==56 && numel(unique(folds))==17 && all(entries.rank==5));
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

rows={};hyb={};checks={};
for ir=shard:nshards:56
  id=ids(ir);fold=folds(ir);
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

  saved=entries(ir,:);
  T0=v.T;
  rowScale=max(abs(B),[],2);Y=((B./rowScale)\(q'./rowScale))'; y=Y(:,1:5);
  [pred,lo,hi]=receiver(packet,B,Hs,fast);
  J=cell(3,1);P5=cell(3,1);
  for kk=1:3
    HH=Hs{kk};G5=HH*B(:,1:5);N0=size(HH,1);
    J{kk}=zeros(N0,2);P5{kk}=J{kk};
    for first=1:256:N0
      ids0=first:min(first+255,N0);
      J{kk}(ids0,:)=roots_block(q*HH(ids0,:)',m,fast).^m/T0;
      P5{kk}(ids0,:)=roots_block(y*G5(ids0,:)',m,fast).^m/T0;
    end
  end
  clear q v Y packet
  v=load(fullfile(a,'cache','truth','multilevel54',id+".mat"),'full');J0=v.full.J;
  [~,baseP]=max(J0,[],1);
  for mm=1:2
    scale=max(J0(:,mm));
    checks{end+1}=struct('record',id,'m',m(mm),'rank',k,'operator_relative_frobenius',Herr,...
      'original_prediction_error',max(abs(pred{1}(nested,mm)-original.predJ(:,mm)))/scale,...
      'original_lower_error',max(abs(lo{1}(nested,mm)-original.lower(:,mm)))/scale,...
      'original_upper_error',max(abs(hi{1}(nested,mm)-original.upper(:,mm)))/scale,...
      'truth12_error',max(abs(J{1}(nested,mm)-J0(:,mm)))/scale);
  end
  for iq=1:5
    n=N(iq);ang=anglesR(iq);ii=max(iq-2,1);
    if iq<=3,ix=1:(48/n):size(H48,1);else,ix=1:5376;end
    T=J{ii}(ix,:); Janchor=J0; Jret12=P5{1}(nested,:); P=P5{ii};
      for mm=1:2
        field=T(:,mm);peak=max(field);
        guess=P(ix,mm);[~,p]=max(guess);err=max(abs(guess-field))/peak;loss=1-field(p)/peak;
        if iq==1
          assert(abs(err-saved.("m"+m(mm)+"_field_error"))<1e-10)
          assert(abs(loss-saved.("m"+m(mm)+"_control_deficit"))<1e-10)
        end
        mixed=guess; corrected=guess;
        if ii==1
            mixed(1:n/12:end)=Janchor(:,mm);
            residual=reshape(Janchor(:,mm)-Jret12(:,mm),12,448);
            corrected=max(0,guess+reshape(real(interpft(residual,n,1)),[],1));
            corrected(1:n/12:end)=Janchor(:,mm);
        end
        [~,ip]=max(mixed); [~,ic]=max(corrected);
        hyb{end+1}=struct('record',id,'m',m(mm),'rank',5,'directions',n,'rotation_deg',ang,...
          'history_field_error',err,'history_location_deficit',loss,...
          'history_mixed_field_error',max(abs(mixed-field))/peak,'history_mixed_location_deficit',1-field(ip)/peak,...
          'history_corrected_field_error',max(abs(corrected-field))/peak,'history_corrected_location_deficit',1-field(ic)/peak);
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

end
validation=struct2table([checks{:}]);assert(max(validation{:,4:end},[],'all')<1e-9)
writetable(validation,fullfile(out,'nested_comparison.csv'));
writetable(struct2table([rows{:}]),fullfile(out,'axis_queries.csv'));
writetable(struct2table([hyb{:}]),fullfile(out,'hybrid_queries.csv'));
end
function [pred,lo,hi]=receiver(packet,B,Hs,fast)
pred=cell(3,1);lo=pred;hi=pred;
for i=1:3
  H=Hs{i};d=decode_block(fast,packet,struct('H',H,'B',B,'G',H*B),...
        struct('chunk_size',256,'numerical_budget',true,'tau',.05,'field_tolerance',.05,'control_tolerance',.05));
  pred{i}=d.predJ;lo{i}=d.axis.lower;hi{i}=d.axis.upper;
end
end

function [v,b]=roots_block(x,m,fast)
if ~fast,[v,b]=cert_rf_root(x,m);return;end
assert(isequal(m,[3 5]))
s=double(TowerAudit.SpatialCycles.Count(x(:)',int32(size(x,1)),int32(5)));
v=s.^(1./m);b=64*eps*size(x,1)*v;
end

function out=decode_block(fast,packet,public,opts)
if nargin<4,opts=struct;end
if ~isfield(opts,'chunk_size'),opts.chunk_size=128;end
if ~isfield(opts,'numerical_budget'),opts.numerical_budget=true;end
t0=tic;
allowed={'version','y','rho','T','m','rank','dimension','samples','identity_fallback','joint','numeric'};
assert(all(ismember(fieldnames(packet),allowed)),'Unexpected packet field.');
allowedPublic={'H','B','G'};assert(all(ismember(fieldnames(public),allowedPublic)),'Unexpected public field.');
validateattributes(packet.y,{'double'},{'2d','real','finite','nonempty'});
validateattributes(packet.T,{'double'},{'scalar','positive','finite'});
y=packet.y;[N,k]=size(y);d=packet.dimension;m=packet.m;
assert(k==packet.rank&&N==packet.samples&&isequal(size(packet.rho),[d-k numel(m)]));
assert(all(packet.rho(:)>=0));
assert(isequal(size(packet.numeric.rho_budget),size(packet.rho)));
assert(isequal(size(packet.numeric.transform_roots),[d numel(m)]));
assert(all(isfinite([packet.rho(:);packet.numeric.rho_budget(:);packet.numeric.transform_roots(:)])));
assert(all(packet.numeric.rho_budget(:)>=0)&&all(packet.numeric.transform_roots(:)>=0));
H=public.H;assert(size(H,2)==d&&all(isfinite(H(:))));
if packet.identity_fallback
    assert(k==d);G=H;dG=zeros(size(G));
else
    B=public.B;assert(isequal(size(B),[d d]));
    if isfield(public,'G'),G=public.G;else,G=H*B;end
    assert(isequal(size(G),size(H))&&all(isfinite(G(:))));
    refG=H*B;declared=abs(G-refG);
    dG=declared+cert_gamma(d)*(abs(H)*abs(B));
end
np=size(H,1);nm=numel(m);tr=tic;predRoot=zeros(np,nm);rfBudget=predRoot;
for first=1:opts.chunk_size:np
    ids=first:min(first+opts.chunk_size-1,np);
    if all(all(y==y(1,:))),x=zeros(N,numel(ids));else,x=y*G(ids,1:k)';end
    [predRoot(ids,:),rfBudget(ids,:)]=roots_block(x,m,fast);
end
predictSeconds=toc(tr);tc=tic;rho=packet.rho;numeric=zeros(np,nm);predictionNumeric=numeric;
if opts.numerical_budget
    rho=rho+packet.numeric.rho_budget;
    [retainedR,retainedBudget]=roots_block(y,m,fast);
    allR=[retainedR+retainedBudget;rho];
    numeric=abs(H)*packet.numeric.transform_roots+dG*allR;
    dotLinf=cert_gamma(k)*(abs(G(:,1:k))*max(abs(y),[],1)');
    if all(all(y==y(1,:))),dotLinf(:)=0;end
    predictionNumeric=rfBudget+cert_linf_root_bound(dotLinf,N,m);
else
    packet.joint.budget(:)=0;
end
predJ=predRoot.^m/packet.T;commonNumericalSeconds=toc(tc);ta=tic;
Eaxis=abs(G(:,k+1:d))*rho;
if opts.numerical_budget
    propagation=cert_gamma(max(1,d-k))*(Eaxis+numeric+predictionNumeric);
    numerical= numeric+predictionNumeric+propagation;
else,numerical=zeros(np,nm);end
axis=makebounds(predRoot,Eaxis,numerical,packet.T,m,predJ,opts);
axisDecisionSeconds=toc(ta);tj=tic;
[Ejoint,jointDetail]=cert_joint_upper(G(:,k+1:d),rho,packet.joint);
joint=makebounds(predRoot,Ejoint,numerical,packet.T,m,predJ,opts);
jointDecisionSeconds=toc(tj);
axis.residual_root_bound=Eaxis;joint.residual_root_bound=Ejoint;
out=struct('m',m,'predRoot',predRoot,'predJ',predJ, ...
    'axis',axis,'joint',joint,'numerical_root_budget',numerical, ...
    'numeric_budget_relative_to_pred_peak',max(numerical,[],1)./max(max(predRoot,[],1),realmin), ...
    'joint_detail',jointDetail,'prediction_seconds',predictSeconds,'decode_seconds',toc(t0), ...
    'common_numerical_seconds',commonNumericalSeconds,'axis_decision_seconds',axisDecisionSeconds, ...
    'joint_decision_seconds',jointDecisionSeconds, ...
    'input_information','retained histories, residual roots, numerical metadata, shared H/B/G', ...
    'formal_directed_rounding_certificate',false);
end
function b=makebounds(R,E,num,T,m,pred,opts)
total=E+num;lo=max(0,R-total).^m/T;hi=(R+total).^m/T;
if opts.numerical_budget
    lo=lo*(1-32*eps);hi=hi*(1+32*eps);
end
assert(all(isfinite([lo(:);hi(:);pred(:)])),'Demand outside representable range.');
b=cert_box_decisions(pred,lo,hi,opts);
end
