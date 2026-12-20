function b=cert_box_decisions(pred,lo,hi,opts)
if nargin<4,opts=struct;end
if ~isfield(opts,'tau'),opts.tau=.05;end
if ~isfield(opts,'field_tolerance'),opts.field_tolerance=.05;end
if ~isfield(opts,'control_tolerance'),opts.control_tolerance=.05;end
assert(isequal(size(pred),size(lo),size(hi)) && all(isfinite([pred(:);lo(:);hi(:)])));
assert(all(lo(:)>=0&lo(:)<=pred(:)&pred(:)<=hi(:)),'Malformed interval.');
assert(opts.tau>=0&&opts.tau<1);
nm=size(pred,2);ML=max(lo,[],1);MU=max(hi,[],1);[~,selected]=max(pred,[],1);
field=zeros(1,nm);control=zeros(1,nm);uniqueController=false(1,nm);
for j=1:nm
    if ML(j)>0
        field(j)=max(max((pred(:,j)-lo(:,j))/ML(j), ...
            (hi(:,j)-pred(:,j))./max(hi(:,j),ML(j))));
    elseif MU(j)==0
        field(j)=0;
    elseif all(pred(:,j)==0)
        field(j)=1;
    else
        field(j)=inf;
    end
    others=hi(:,j);others(selected(j))=0;Uother=max(others);
    if Uother==0,control(j)=0;else,control(j)=max(0,1-lo(selected(j),j)/Uother);end
    uniqueController(j)=lo(selected(j),j)>Uother;
end
b=struct('lower',lo,'upper',hi,'peak_lower',ML,'peak_upper',MU, ...
    'field_bound',field,'control_bound',control,'selected_index',selected, ...
    'inner',lo>=(1-opts.tau)*MU,'outer',hi>=(1-opts.tau)*ML, ...
    'unique_controller',uniqueController, ...
    'accepted',field<=opts.field_tolerance&control<=opts.control_tolerance);
end
