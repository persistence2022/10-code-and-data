function measure_planned_fields(root,out,fast)
if nargin < 2, out=fullfile(root,'query_blocks'); end
if nargin < 3, fast=false; end
if ~isfolder(out), mkdir(out); end
a=fullfile(root,'project','analysis');
addpath(a,fullfile(a,'certificate','src'));
if fast, NET.addAssembly(fullfile(root,'mechanics','SpatialCycles.dll')); end
ops=fullfile(a,'mechanics','multistation_operator_midpoint.mat');
model=load(ops,'H');
H=model.H/1e6;
Hhash=fatigue.sha256(ops,'file');
codeHash=fatigue.sha256([mfilename('fullpath') '.m'],'file');
R=load(fullfile(a,'mechanics','orientation','orientation_fields.mat'),'angles','rotationMatrices');
assert(isequal(R.angles,[0 22.5 45]) && isequal(size(H),[5376 54]));
maps={H,H*kron(eye(18),R.rotationMatrices(:,:,2)),H*kron(eye(18),R.rotationMatrices(:,:,3))};
rates=[3 5];
prices=readtable(fullfile(root,'query','paired_transmission_contracts.csv'),'TextType','string');
prices=sortrows(prices(endsWith(prices.record,"s1"),:),'record');
assert(height(prices)==56 && numel(unique(prices.record))==56 && numel(unique(prices.fold))==17);
ref=readtable(fullfile(root,'query_blocks','axis_queries.csv'),'TextType','string');
bytes=zeros(height(prices),3);
for i=1:height(prices)
    id=prices.record(i);
    fold=prices.fold(i);
    record=load(fullfile(a,'cache','records',id+".mat"),'q_multi','mu_multi','T','dt','t0','record_id','record_sha256');
    raw=record.q_multi-record.mu_multi;
    base=load(fullfile(a,'cache','truth','multilevel54',id+".mat"),'full');
    assert(id==string(record.record_id) && strcmp(base.full.source_sha256,record.record_sha256));
    [~,p0]=max(base.full.J,[],1);
    envelope=struct('version','cycle_packet ','record_id',char(id),'model','multilevel54', ...
        'fold_id',char(fold),'H_sha256',Hhash,'execution_sha256',codeHash, ...
        'samples',size(raw,1),'channels',size(raw,2),'time0_s',record.t0,'step_s',record.dt, ...
        'duration_s',record.T,'mean_source_components',record.mu_multi, ...
        'source_matrix_sha256',record.record_sha256,'stress_units','MPa','target_exponents',rates, ...
        'centering','record mean removed; additive constants do not change range target');
    for j=1:3
        op=maps{j};
        J=zeros(size(H,1),2);
        for s=1:256:size(H,1)
            ix=s:min(s+255,size(H,1));
            values=raw*op(ix,:)';
            if fast
                counts=double(TowerAudit.SpatialCycles.Count(values(:)',int32(size(raw,1)),int32(5)));
                r=counts.^(1./rates);
            else
                r=cert_rf_root(values,rates);
            end
            J(ix,:)=r.^rates/record.T;
        end
        if j==1
            assert(all(max(abs(J-base.full.J),[],1)./max(base.full.J,[],1)<1e-9));
        end
        for k=1:2
            entry=ref(ref.record==id & ref.directions==12 & ref.rotation_deg==R.angles(j) & ref.m==rates(k),:);
            assert(height(entry)==1);
            assert(abs(entry.reported_axis_bytes_incl_basis-prices.axis_bytes(i))<1e-6);
            assert(entry.reported_fixed_fields_bytes==prices.fixed_bytes(i));
            peak=max(J(:,k));
            assert(abs(1-J(p0(k),k)/peak-entry.original_point_deficit)<1e-9);
            assert(abs(max(abs(J(:,k)-base.full.J(:,k)))/peak-entry.linear_or_unchanged_field_error)<1e-9);
        end
        file=[tempname(out) '.mat'];
        sizeInfo=fatigue.measure_package(file,struct('J',J,'envelope',envelope),false);
        bytes(i,j)=sizeInfo.bytes;
    end
end
assert(all(bytes==prices.fixed_bytes,'all'));
costs=table(prices.record,prices.fold,bytes(:,1),bytes(:,2),bytes(:,3),sum(bytes,2),prices.axis_bytes, ...
    'VariableNames',{'record','fold','bytes_0_deg','bytes_22_5_deg','bytes_45_deg','planned_bytes','axis_bytes_incl_basis'});
writetable(costs,fullfile(out,'planned_direction_costs.csv'));
end
