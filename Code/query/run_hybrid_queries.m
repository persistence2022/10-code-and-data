function results=run_hybrid_queries(projectRoot,out)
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
rows={};
for ir=1:3
  id=ids(ir);fold=folds(ir);fprintf('Starting %s\n',id);
  v=load(fullfile(a,'results','evaluation','multilevel54',fold,'public_response_POD.mat'),'public');
  B=v.public.B;assert(isequal(size(B),[54 54]));
  energy=readtable(fullfile(a,'energy_only_baseline','results','evaluation','energy_only_records.csv'),'TextType','string');
  saved=energy(energy.record_id==id & energy.method=="response_POD" & energy.model=="multilevel54",:);
  assert(height(saved)==1 && saved.rank==5);
  v=load(fullfile(a,'cache','records',id+".mat"),'q_multi','mu_multi','T');
  q=v.q_multi-v.mu_multi;
  rowScale=max(abs(B),[],2);Y=((B./rowScale)\(q'./rowScale))'; y=Y(:,1:5);
  T0=v.T; clear q v Y
  for ii=1:3
    Gr=Hs{ii}*B(:,1:5);
    P=zeros(size(Gr,1),2);
    for jj=1:128:size(P,1)
      select=jj:min(jj+127,size(P,1));
      P(select,:)=cert_rf_root(y*Gr(select,:)',m).^m/T0;
    end
    if ii==1
      sets=1:3;
    else
      sets=ii+2;
    end
    for iq=sets
      n=N(iq);ang=anglesR(iq);
      if iq<=3
        ix=1:(48/n):size(H48,1);T=A.fields{iq,2,ir};
      else
        ix=1:5376;T=R.J(:,:,ii,2,ir);
      end
      Janchor=A.fields{1,2,ir};
      if ii==1,Jret12=P(nested,:);end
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
        rows{end+1}=struct('record',id,'m',m(mm),'rank',5,'directions',n,'rotation_deg',ang,...
          'history_field_error',err,'history_location_deficit',loss,...
          'history_mixed_field_error',max(abs(mixed-field))/peak,'history_mixed_location_deficit',1-field(ip)/peak,...
          'history_corrected_field_error',max(abs(corrected-field))/peak,'history_corrected_location_deficit',1-field(ic)/peak);
      end
    end
  end
  fprintf('Finished rank-five history %s after %.2fs\n',id,toc(tic0));
end
results=struct2table([rows{:}]);assert(height(results)==30);
writetable(results,fullfile(out,'hybrid_queries.csv'));
end
