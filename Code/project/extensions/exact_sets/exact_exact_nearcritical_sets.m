function [inner,outer,competitorUpper]=exact_exact_nearcritical_sets(lo,hi,tau)
validateattributes(lo,{'double'},{'2d','nonempty','real','finite','nonnegative'});
validateattributes(hi,{'double'},{'size',size(lo),'real','finite','nonnegative'});
validateattributes(tau,{'double'},{'scalar','real','finite','>=',0,'<',1});
assert(all(lo<=hi,'all'),'Invalid interval endpoints.');
[P,nm]=size(hi);competitorUpper=zeros(P,nm);
if P>1
 for j=1:nm
  [peak,index]=max(hi(:,j));competitorUpper(:,j)=peak;
  competitor=hi(:,j);competitor(index)=-inf;
  competitorUpper(index,j)=max(competitor);
 end
end
inner=lo>=(1-tau)*competitorUpper;
outer=hi>=(1-tau)*max(lo,[],1);
end
