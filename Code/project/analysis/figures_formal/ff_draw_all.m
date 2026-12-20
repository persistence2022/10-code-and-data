function items=ff_draw_all(D,out)
setappdata(0,'FF_LAYOUT_ONLY',D.layout_only);cleanup=onCleanup(@()rmappdata(0,'FF_LAYOUT_ONLY'));
items={coverage(D,out),bounds(D,out),utility(D,out),increments(D,out),energy(D,out),cost(D,out)};
if ~D.layout_only||(isfield(D,'layout_spatial')&&D.layout_spatial),items{end+1}=fields(D,out);end
items{end+1}=sensitivity(D,out);
end
function item=coverage(D,out)
[f,a]=canvas(12,[2 2]);B=D.base;families=unique(B.family,'stable');speed=unique(B.wind_speed);
cols=[0 .447 .698;.835 .369 0;0 .620 .451];R={};
for j=1:numel(families)
 v=zeros(size(speed));for k=1:numel(speed)
  q=B(B.family==families(j)&B.wind_speed==speed(k),:);v(k)=height(q);
  R{end+1}=struct('family',families(j),'wind_speed',speed(k),'records',height(q),'groups',numel(unique(q.group_id)));
 end
 plot(a(1),speed,v,'-o','Color',cols(j,:),'MarkerSize',4,'DisplayName',families(j));
end
panel(a(1),'a','Operating-condition coverage');xlabel(a(1),'Wind speed (m/s)');ylabel(a(1),'Records');legend(a(1),'Location','best','Box','off');
blocks=sort(unique(B.validation_block));F=D.folds;M=zeros(numel(blocks));
for j=1:numel(blocks),for k=1:numel(blocks)
 z=F(F.fold_id==blocks(j)&F.block_id==blocks(k),:);assert(~isempty(z));r=unique(z.role);assert(numel(r)==1);
 if r=="train",M(j,k)=1;elseif r=="calibration",M(j,k)=2;elseif any(r==["test","test_internal"]),M(j,k)=3;else,error('FF:FoldRole','Unknown role %s',r);end
end,end
rectmap(a(2),M,[.89 .92 .94;.9 .65 .15;0 .447 .698],.5);
set(a(2),'XTick',[1 5 9 13 17],'YTick',[1 5 9 13 17],'YDir','reverse');
panel(a(2),'b','Complete blocks stay together');xlabel(a(2),'Source block');ylabel(a(2),'Outer fold');
lh=gobjects(3,1);rolecols=[.89 .92 .94;.9 .65 .15;0 .447 .698];
for k=1:3,lh(k)=patch(a(2),[NaN NaN NaN],[NaN NaN NaN],rolecols(k,:),'EdgeColor','none');end
legend(a(2),lh,{'Train','Calibration','Test'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8.5);
for j=1:numel(families)
 q=B(B.family==families(j),:);[~,ix]=sort(q.record_id);x=j+linspace(-.20,.20,height(q))';
 plot(a(3),x,q.duration_s(ix),'.','Color',cols(j,:),'MarkerSize',6);
 plot(a(4),x,q.samples(ix),'.','Color',cols(j,:),'MarkerSize',6);
end
set(a(3:4),'XTick',1:numel(families),'XTickLabel',cellstr(families));
panel(a(3),'c','Record duration');ylabel(a(3),'Duration (s)');xlim(a(3),[.5 numel(families)+.5]);
panel(a(4),'d','Temporal information per record');ylabel(a(4),'Samples');xlim(a(4),[.5 numel(families)+.5]);
data=struct('coverage',struct2table([R{:}]),'records',B(:,{'record_id','group_id','validation_block','family','wind_speed','duration_s','samples'}), ...
 'fold_roles',array2table(M,'VariableNames',cellstr("block_"+(1:17))));
caption="Data coverage and complete-block internal evaluation. (a) Record counts across the observed wind-speed and operating families. (b) The frozen 17-fold assignment, using complete source blocks for training (light grey), calibration (ochre) and testing (blue). (c,d) Record durations and sample counts; deterministic horizontal offsets separate records and have no physical meaning. The analysis comprises 336 records in 102 groups; six diagnostic records are outside this test population. Stations, channels and response points are correlated components of a record.";
finding=sprintf('The plotted outer-test population contains %d records, %d groups and %d complete blocks.',height(B),numel(unique(B.group_id)),numel(blocks));
item=ff_export(f,out,"F02_archive_design",caption,finding,"Evaluation design",data);
end
function item=bounds(D,out)
[f,a]=canvas(13,[2 2]);T=D.all(D.all.model=="multilevel54"&D.all.summary=="joint8_anchor16"&D.all.m==3,:);
methods=["PCA","response_POD"];data={};
for j=1:2
 V=T(T.method==methods(j),:);[c,m]=style(methods(j));
 for h=1:2
  if h==1,x=V.field_error;y=V.field_bound;else,x=V.control_deficit;y=V.control_bound;end
  xt=transform(x);yt=transform(y);finite=isfinite(yt);over=max([1;xt(isfinite(xt));yt(finite)])*1.08;
  yt(~finite)=over;plot(a(h),xt,yt,'.','Color',c,'MarkerSize',3,'DisplayName',methods(j));
  if any(~finite),text(a(h),.02,.95-.07*(j-1),sprintf('%s: %d nonfinite upper bounds at overflow',methods(j),sum(~finite)),'Units','normalized','FontSize',8);end
 end
 ranks=unique(V.rank);for k=1:numel(ranks)
  U=V(V.rank==ranks(k),:);w=ff_weights(U);ef=ff_quantile(U.field_error,w,[.5 .95]);bf=ff_quantile(U.field_bound,w,[.5 .95]);
  ec=ff_quantile(U.control_deficit,w,[.5 .95]);bc=ff_quantile(U.control_bound,w,[.5 .95]);
  data{end+1}=struct('method',methods(j),'rank',ranks(k),'field_error_median',ef(1),'field_error_p95',ef(2),'field_bound_median',bf(1),'field_bound_p95',bf(2), ...
   'control_error_median',ec(1),'control_error_p95',ec(2),'control_bound_median',bc(1),'control_bound_p95',bc(2));
 end
 P=struct2table([data{:}]);P=P(P.method==methods(j),:);
 for h=1:2
  key="field";if h==2,key="control";end
  plot(a(h+2),P.rank,transform(P.(key+"_error_median")),['-' m],'Color',c,'MarkerSize',3,'DisplayName',methods(j)+" actual median");
  plot(a(h+2),P.rank,transform(P.(key+"_bound_median")),'--','Color',c,'DisplayName',methods(j)+" bound median");
  plot(a(h+2),P.rank,transform(P.(key+"_bound_p95")),':','Color',c,'DisplayName',methods(j)+" bound p95");
 end
end
for h=3:4
 lines=findobj(a(h),'Type','line');values=[];for j=1:numel(lines),v=lines(j).YData;values=[values v(isfinite(v))];end
 cap=1.12*max([transform(.05),values]);nonfiniteCount=0;
 for j=1:numel(lines)
  v=lines(j).YData;bad=~isfinite(v);if any(bad)
   x=lines(j).XData;v(bad)=cap;lines(j).YData=v;nonfiniteCount=nonfiniteCount+sum(bad);
   plot(a(h),x(bad),v(bad),'^','Color',lines(j).Color,'MarkerSize',4,'HandleVisibility','off');
  end
 end
 if nonfiniteCount>0,text(a(h),.02,.96,sprintf('%d nonfinite summaries at overflow',nonfiniteCount),'Units','normalized','FontSize',8.5,'VerticalAlignment','top');end
end
for h=1:2
 lim=max([a(h).XLim a(h).YLim transform(.05)]);plot(a(h),[0 lim],[0 lim],'-','Color',[.5 .5 .5],'HandleVisibility','off');xline(a(h),transform(.05),':','HandleVisibility','off');yline(a(h),transform(.05),':','HandleVisibility','off');xlim(a(h),[0 lim]);ylim(a(h),[0 lim]);
 xlabel(a(h),'Actual error');ylabel(a(h),'Returned upper bound');error_ticks(a(h),'xy');
end
panel(a(1),'a','Whole-field error: every prescribed rank');panel(a(2),'b','Selected-point deficit: every rank');
panel(a(3),'c','Field accuracy and certification');panel(a(4),'d','Selected-location accuracy and certification');
for h=3:4,xlabel(a(h),'Retained dimension');ylabel(a(h),'Relative error');yline(a(h),transform(.05),':','HandleVisibility','off');error_ticks(a(h),'y');end
legend(a(1),'Location','northwest','Box','off');legend(a(3),'Location','northeast','Box','off','FontSize',7.5);
caption="Returned bounds and directly scored errors for the primary multistation recovery, m = 3, using the prespecified joint8_anchor16 packet. (a,b) Every outer-test record and prescribed rank is plotted, including FULL fallback. (c,d) Group-equal weighted medians and 95th percentiles across records at each rank. Solid lines show actual medians; dashed and dotted lines show bound medians and upper percentiles. Exact zeros are retained through the monotone display transform log10(1 + error/0.05); tick labels give original error values. Any nonfinite bound is explicitly marked as overflow. The grey threshold denotes the 5% engineering criterion.";
finding=sprintf('%d all-rank record rows are displayed; maximum scored bound violation is %.6g.',height(T),max(T.bound_violation));
item=ff_export(f,out,"F03_bound_accuracy_rank",caption,finding,"P1; H3",struct('all_rank',T,'rank_summary',struct2table([data{:}])));
end
function item=utility(D,out)
[f,a]=canvas(12,[2 2]);models=["multilevel54","single6"];modes=["axis","joint8","axis_anchor16","joint8_anchor16"];
P=D.summary(D.summary.analysis=="m3_primary",:);C=D.ci(D.ci.scheme=="family_stratified"&D.ci.reference=="",:);
for mo=1:2,for j=1:2
 method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);
 for k=1:4
  s=P(P.model==models(mo)&P.method==method&P.summary==modes(k),:);assert(height(s)==1);
  x=k+(j-1.5)*.18;
  for h=1:2
   metric="group_certified_compression_rate";if h==2,metric="weighted_median_payload";end
   c=C(C.model==models(mo)&C.method==method&C.summary==modes(k)&C.metric==metric,:);assert(height(c)==1);
   errorbar(a((mo-1)*2+h),x,c.estimate,c.estimate-c.ci_low,c.ci_high-c.estimate,mk,'Color',col,'LineWidth',1.2,'MarkerSize',5,'DisplayName',method);
  end
 end
end
for h=1:2,ax=a((mo-1)*2+h);set(ax,'XTick',1:4,'XTickLabel',{'Axis','Joint','Axis + anchors','Joint + anchors'},'XTickLabelRotation',18);xlim(ax,[.6 4.4]);end
yline(a((mo-1)*2+1),.5,':','50% target','LabelHorizontalAlignment','left');yline(a((mo-1)*2+2),.75,':','75% target','LabelHorizontalAlignment','left');
ylim(a((mo-1)*2+1),[0 1.04]);ylabel(a((mo-1)*2+1),'Groups with certified compression');ylabel(a((mo-1)*2+2),'Weighted median bytes / FULL');
end
panel(a(1),'a','Multistation recovery: acceptance');panel(a(2),'b','Multistation recovery: payload');
panel(a(3),'c','Single-interface comparator: acceptance');panel(a(4),'d','Single-interface comparator: payload');
h=findobj(a(1),'Type','errorbar');legend(a(1),h([end end-4]),{'PCA','POD'},'Location','best','Box','off');
caption="Acceptance and actual payload for all 16 frozen combinations of recovery model, basis and packet summary at m = 3. A group is accepted only if all its records are compressed and both returned bounds are at most 5%. Every fallback contributes its FULL payload and, in a mixed compressed/FULL cohort, its share of the common basis. Points and 95% intervals use the prespecified 2,000 family-stratified paired complete-block bootstrap; the payload statistic is the group-equal weighted median including amortized public-basis bytes. Dotted lines mark the jointly required 50% group-acceptance and 75% payload targets. Intervals characterize the composition of the observed archive blocks.";
finding=sprintf('%d of the 16 frozen combinations satisfy both point-estimate utility targets.',sum(P.utility_both));
item=ff_export(f,out,"F04_acceptance_payload",caption,finding,"UTILITY",struct('summary',P,'confidence',C));
end
function item=increments(D,out)
[f,a]=canvas(17,[3 2]);models=["multilevel54","single6"];
pairs=["joint8","axis";"axis_anchor16","axis";"joint8_anchor16","joint8";"joint8_anchor16","axis_anchor16"];
names={'Joint - axis','Anchors on axis','Anchors on joint','Joint with anchors'};
C=D.ci(D.ci.scheme=="family_stratified"&D.ci.reference~=""&D.ci.method~="response_POD_minus_PCA",:);
for mo=1:2,for k=1:4,for j=1:2
 method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);y=k+(j-1.5)*.17;
 for h=1:2
  metric="group_certified_compression_rate_difference";if h==2,metric="weighted_median_payload_difference";end
  c=C(C.model==models(mo)&C.method==method&C.summary==pairs(k,1)&C.reference==pairs(k,2)&C.metric==metric,:);assert(height(c)==1);
  ci_horizontal(a((mo-1)*2+h),c.estimate,c.ci_low,c.ci_high,y,col,mk);
 end
end,end
for h=1:2,ax=a((mo-1)*2+h);set(ax,'YTick',1:4,'YTickLabel',names,'YDir','reverse');ylim(ax,[.5 4.5]);xline(ax,0,':');end
xlabel(a((mo-1)*2+1),'Change in group acceptance');xlabel(a((mo-1)*2+2),'Change in weighted median payload');
end
panel(a(1),'a','Multistation: acceptance gains');panel(a(2),'b','Multistation: payload changes');
panel(a(3),'c','Single interface: acceptance gains');panel(a(4),'d','Single interface: payload changes');
S=D.summary(ismember(D.summary.analysis,["m3_primary","m5_at_m3_rank"]),:);
for mo=1:2
 for j=1:2
  method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);
  for k=1:4
   mode=["axis","joint8","axis_anchor16","joint8_anchor16"];q=S(S.model==models(mo)&S.method==method&S.summary==mode(k),:);
   x=q.group_certified_compression_rate(q.analysis=="m3_primary");y=q.group_certified_compression_rate(q.analysis=="m5_at_m3_rank");
   modeMarkers={'o','s','^','d'};plot(a(4+mo),x,y,modeMarkers{k},'Color',col,'MarkerSize',5,'DisplayName',method);
  end
 end
 plot(a(4+mo),[0 1],[0 1],':','Color',[.5 .5 .5]);xlim(a(4+mo),[-.02 1.08]);ylim(a(4+mo),[-.02 1.08]);
 xlabel(a(4+mo),'Group acceptance, m = 3');ylabel(a(4+mo),'Group acceptance, m = 5');
end
panel(a(5),'e','Exponent sensitivity: multistation');panel(a(6),'f','Exponent sensitivity: single interface');
caption="Paired effects of additional residual information and sensitivity to the fatigue exponent. (a–d) All four predeclared summary contrasts, with PCA in orange and POD in blue, are shown as paired differences and 95% family-stratified complete-block bootstrap intervals. Positive acceptance changes and negative payload changes favour the added information. (e,f) Each summary retains its own m = 3-selected ranks for evaluation at m = 5. Additional information can permit lower primary ranks, so differences between summaries at m = 5 combine their information content with their distinct primary selections; they are not comparisons at a common rank. Circles, squares, triangles and diamonds denote axis, joint8, axis_anchor16 and joint8_anchor16. The diagonal denotes unchanged acceptance.";
item=ff_export(f,out,"F05_information_increment",caption,"All predeclared paired contrasts are retained, including zero and adverse changes; m5 is scored at the original m3 rank.","H3; P1m5",struct('paired_ci',C,'exponent_summary',S));
end
function item=energy(D,out)
[f,a]=canvas(17,[3 2]);models=["multilevel54","single6"];E=D.decisions(logical(D.decisions.selected),:);
for mo=1:2
 blocks=sort(unique(E.fold_id(E.model==models(mo))));
 for j=1:2
  method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);V=E(E.model==models(mo)&E.method==method,:);[ok,ix]=ismember(blocks,V.fold_id);assert(all(ok));V=V(ix,:);
  plot(a(mo),1:17,V.rank,['-' mk],'Color',col,'MarkerSize',4,'DisplayName',method);
  plot(a(mo+2),1:17,V.energy_threshold,['-' mk],'Color',col,'MarkerSize',4,'DisplayName',method);
 end
 xlabel(a(mo),'Held-out block index');ylabel(a(mo),'Calibration-selected rank');xlim(a(mo),[.5 17.5]);yl=ylim(a(mo));ylim(a(mo),[yl(1) yl(2)*1.25]);
 legend(a(mo),'Location','best','Box','off');
 xlabel(a(mo+2),'Held-out block index');ylabel(a(mo+2),'Locked energy threshold');xlim(a(mo+2),[.5 17.5]);ylim(a(mo+2),[.89 1.01]);
end
panel(a(1),'a','Energy selection: multistation');panel(a(2),'b','Energy selection: single interface');
panel(a(3),'c','Thresholds: multistation');panel(a(4),'d','Thresholds: single interface');
S=D.summary(ismember(D.summary.analysis,["energy_m3","m3_primary"]),:);
for mo=1:2
 for j=1:2
  method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);
  V=S(S.model==models(mo)&S.method==method,:);
  energyRow=V(V.analysis=="energy_m3",:);
  pure=D.energy_only_summary(D.energy_only_summary.model==models(mo)&D.energy_only_summary.method==method,:);assert(height(pure)==1);
  assert(abs(pure.axis_original_payload_ratio_deployment_weighted_median-energyRow.weighted_median_payload)<1e-10,'FF:EnergyInterfaceMismatch','Supplement does not match the fixed-rank axis-packet deployment.');
  axisBytes=energyRow.weighted_median_payload;pureBytes=pure.energy_only_payload_ratio_weighted_median;actualPass=energyRow.group_actual_pass_compression_rate;
  plot(a(mo+4),[pureBytes axisBytes],[actualPass actualPass],':','Color',col,'LineWidth',1.1);
  plot(a(mo+4),axisBytes,actualPass,'x','Color',col,'MarkerSize',9,'LineWidth',1.5);
  plot(a(mo+4),pureBytes,actualPass,'d','Color',col,'MarkerSize',6,'LineWidth',1.2);
  q=V(V.analysis=="m3_primary",:);plot(a(mo+4),q.weighted_median_payload,q.group_certified_compression_rate,mk,'Color',col,'MarkerSize',5);
 end
 xline(a(mo+4),.75,':');yline(a(mo+4),.5,':');ylim(a(mo+4),[-.02 1.05]);xlabel(a(mo+4),'Weighted median bytes / FULL');ylabel(a(mo+4),'Groups passing both 5% criteria');
end
panel(a(5),'e','Frozen test outcomes: multistation');panel(a(6),'f','Frozen test outcomes: single interface');
lh(1)=plot(a(5),nan,nan,'x','Color',[.4 .4 .4],'MarkerSize',8,'LineWidth',1.2);
lh(2)=plot(a(5),nan,nan,'d','Color',[.4 .4 .4],'MarkerSize',6,'LineWidth',1.2);
lh(3)=plot(a(5),nan,nan,'o','Color',[.4 .4 .4],'MarkerSize',5);
lg=legend(a(5),lh,{'Fixed-rank axis packet','Fixed-rank histories only','Certificate-selected rank'},'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',8.5);lg.Layout.Tile='south';
caption="Calibration-locked ranks under two packet interfaces compared with per-record certificate selection. (a–d) Each calibration block selects among the five predeclared energy thresholds, with FULL fallback when necessary. Ranks and locked thresholds are displayed separately. (e,f) Crosses show the fixed-rank strategy using the original axis-certificate packet. Diamonds show actual retained-history-only package bytes at those same locked ranks, with identical shared point predictions; horizontal connectors identify each pair. Both fixed-rank deployments are scored by actual dual-criterion success. Circles for PCA and squares for POD show returned-bound acceptance for the four certificate-selected packet recipes. Payloads use group-equal weighted medians and grouped_statistics deployment-cohort public-basis allocation. All outer-test records and FULL fallbacks remain included. The separate retained-history-only supplement measures package bytes, transform, writing and readback; no axis receiver timing is assigned to that interface.";
item=ff_export(f,out,"F06_calibrated_energy",caption,sprintf('%d locked energy decisions use threshold 1 (FULL fallback); the two measured payload interfaces share their frozen ranks and point predictions.',sum(E.energy_threshold==1)),"P1; baseline comparison",struct('locked_decisions',E,'outcomes',S,'axis_strategy_records',D.energy,'history_only_summary',D.energy_only_summary,'history_only_records',D.energy_only_records));
end
function item=cost(D,out)
[f,a]=canvas(17,[3 2]);models=["multilevel54","single6"];S=D.storage;P=D.summary(D.summary.analysis=="m3_primary",:);
[sourceCostRecords,sourceCostSummary]=ff_source_costs(D.selected);
for mo=1:2
 V=S(S.model==models(mo),:);names=string(V.baseline);short=names;
 short(names=="FULL_ZIP")="ZIP";short(names=="RF_FIELD_exact_fixed_H_m3m5")="RF field";short(names=="known_operator_response_nullspace")="Response space";
 for k=1:height(V)
  patch(a(mo),k+[-.28 .28 .28 -.28],[0 0 V.weighted_median_ratio(k) V.weighted_median_ratio(k)],[.75 .81 .85],'EdgeColor',[.4 .4 .4],'LineWidth',.8);
  plot(a(mo),[k k],[V.weighted_median_ratio(k) V.weighted_p95_ratio(k)],'-','Color',[.35 .35 .35],'LineWidth',1.3);
  plot(a(mo),k,V.weighted_p95_ratio(k),'_','Color',[.35 .35 .35]);
 end
 set(a(mo),'XTick',1:height(V),'XTickLabel',cellstr(short),'XTickLabelRotation',15);ylabel(a(mo),'Actual file bytes / FULL');
end
panel(a(1),'a','Reference storage: multistation');panel(a(2),'b','Reference storage: single interface');
for mo=1:2
 for j=1:2
  method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);V=P(P.model==models(mo)&P.method==method,:);
  [~,ix]=ismember(["axis","joint8","axis_anchor16","joint8_anchor16"],V.summary);V=V(ix,:);
  Q=sourceCostSummary(sourceCostSummary.model==models(mo)&sourceCostSummary.method==method,:);
  [ok,jx]=ismember(V.summary,Q.summary);assert(all(ok));Q=Q(jx,:);
  plot(a(mo+2),1:4,V.encoder_seconds_weighted_median,['-' mk],'Color',col,'MarkerSize',4,'DisplayName',method+" selected encoder");
  plot(a(mo+2),1:4,V.receiver_seconds_weighted_median,['--' mk],'Color',col,'MarkerSize',4,'DisplayName',method+" remote receiver");
  plot(a(mo+2),1:4,Q.source_rank_search_kernels_seconds_weighted_median,[':' mk],'Color',col,'MarkerSize',4,'DisplayName',method+" source search");
 end
 set(a(mo+2),'XTick',1:4,'XTickLabel',{'Axis','Joint','Axis + anchors','Joint + anchors'},'XTickLabelRotation',18);
 ylabel(a(mo+2),'Recorded kernel work (s)');
end
panel(a(3),'c','Source and receiver: multistation');panel(a(4),'d','Source and receiver: single interface');lg=legend(a(3),'Orientation','horizontal','NumColumns',3,'Box','off','FontSize',8.5);lg.Layout.Tile='south';
base=D.all(D.all.method=="PCA"&D.all.summary=="axis"&D.all.rank==1&D.all.m==3,:);
refrows={};costnames=["FULL write","ZIP build","RF field build","FULL receiver"];
for mo=1:2
 V=base(base.model==models(mo),:);w=ff_weights(V);
 needed={'full_reference_seconds','full_zip_seconds','full_serialization_seconds','rf_field_serialization_seconds'};
 assert(all(ismember(needed,V.Properties.VariableNames)),'FF:CostSchema','Measured reference writing/compute times are required.');
 values=[V.full_serialization_seconds,V.full_serialization_seconds+V.full_zip_seconds,V.full_reference_seconds+V.rf_field_serialization_seconds,V.full_reference_seconds];
 for k=1:4
  q=ff_quantile(values(:,k),w,[.5 .95]);
  patch(a(mo+4),k+[-.28 .28 .28 -.28],[0 0 q(1) q(1)],[.75 .81 .85],'EdgeColor',[.4 .4 .4],'LineWidth',.8);
  plot(a(mo+4),[k k],q,'-','Color',[.35 .35 .35]);plot(a(mo+4),k,q(2),'_','Color',[.35 .35 .35]);
  refrows{end+1}=struct('model',models(mo),'measured_operation',costnames(k),'weighted_median_seconds',q(1),'weighted_p95_seconds',q(2));
 end
 set(a(mo+4),'XTick',1:4,'XTickLabel',cellstr(costnames),'XTickLabelRotation',18);ylabel(a(mo+4),'Measured computation and writing (s)');
end
panel(a(5),'e','Reference operations: multistation');panel(a(6),'f','Reference operations: single interface');
caption="Actual storage and computation costs for source-local screening and selected-packet transmission. (a,b) Bars show group-equal weighted median serialized bytes and whiskers the weighted 95th percentile. FULL retains source histories; ZIP is an actual lossless archive; RF_FIELD supplies the fixed 5,376-point fatigue range-power rates at exponents 3 and 5; response-space storage removes deterministic operator null directions. Its bytes are measured, while its numerical error enclosure uses full-reference scorer roots. RF_FIELD supplies fixed outputs, while retained-history packets support new linear queries under their declared interface. (c,d) The source constructs and evaluates candidate packets locally using public H/B, then transmits only the selected packet or FULL fallback. Source search is the per-record sum of sequential_encoder_seconds and sequential_receiver_seconds, summarized after addition; it is derived kernel work, not a separately timed end-to-end latency. Selected-rank encoder kernels and the remote selected-packet receiver kernels are shown separately. Receiver times contain prediction, numerical-budget and residual-constraint kernels; public-operator assembly, entry validation and package reading are outside that timer. Anchor modes include the shared axis/joint enhancement routine. (e,f) Reference operations comprise FULL writing, FULL writing plus ZIP creation, full field/rainflow computation plus RF_FIELD writing, and the full field/rainflow receiver kernel. RF_FIELD and FULL receiver reuse the same full-reference compute measurement. All fallbacks remain included.";
keep=intersect({'record_id','model','group_id','full_reference_seconds','full_zip_seconds','full_serialization_seconds','rf_field_serialization_seconds','full_package_bytes','zip_package_bytes','rf_field_package_bytes','nullspace_payload_ratio'},base.Properties.VariableNames,'stable');
item=ff_export(f,out,"F07_actual_cost",caption,"Source rank-screening work is added per record before weighted summarization; communication bytes describe the final selected packet. Reference interfaces retain their measured file sizes.","COST",struct('storage',S,'method_costs',P,'source_search_records',sourceCostRecords,'source_search_summary',sourceCostSummary,'reference_costs',base(:,keep),'reference_summary',struct2table([refrows{:}])));
end
function item=sensitivity(D,out)
[f,a]=canvas(21,[4 2]);models=["multilevel54","single6"];S=D.summary;
T=S(ismember(S.analysis,["m3_primary","m3_tolerance_sensitivity"]),:);
for mo=1:2,for j=1:2
 method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);
 V=T(T.model==models(mo)&T.method==method&T.summary=="joint8_anchor16",:);V=sortrows(V,'tolerance');
 plot(a(mo),100*V.tolerance,V.group_certified_compression_rate,['-' mk],'Color',col,'MarkerSize',4,'DisplayName',method);
end
xlabel(a(mo),'Joint field and location tolerance (%)');ylabel(a(mo),'Group acceptance');ylim(a(mo),[-.02 1.03]);legend(a(mo),'Location','best','Box','off');end
panel(a(1),'a','Tolerance: multistation');panel(a(2),'b','Tolerance: single interface');
M=S(ismember(S.analysis,["m5_at_m3_rank","m5_reselected"]),:);
for mo=1:2,for j=1:2
 method=["PCA","response_POD"];method=method(j);[col,mk]=style(method);
 for mode=["axis","joint8","axis_anchor16","joint8_anchor16"]
  V=M(M.model==models(mo)&M.method==method&M.summary==mode,:);
  plot(a(mo+2),V.rank_weighted_median(V.analysis=="m5_at_m3_rank"),V.rank_weighted_median(V.analysis=="m5_reselected"),mk,'Color',col,'MarkerSize',5);
 end
end
lim=max([a(mo+2).XLim a(mo+2).YLim]);plot(a(mo+2),[0 lim],[0 lim],':','Color',[.5 .5 .5]);xlabel(a(mo+2),'Median rank, m = 3');ylabel(a(mo+2),'Reselected median rank, m = 5');end
panel(a(3),'c','Exponent-specific rank: multistation');panel(a(4),'d','Exponent-specific rank: single interface');
for mo=1:2
 V=D.all(D.all.model==models(mo)&D.all.summary=="joint8_anchor16"&D.all.method=="response_POD"&D.all.m==3,:);
 x=sort(V.numeric_root_budget_relative_peak);y=(1:numel(x))'/numel(x);plot(a(5),max(x,realmin),y,'LineWidth',1.2,'DisplayName',models(mo));
end
set(a(5),'XScale','log');xlabel(a(5),'Numerical root budget / predicted peak');ylabel(a(5),'Fraction of all-rank rows');legend(a(5),'Location','best','Box','off');panel(a(5),'e','Recorded numerical budgets');
C=D.ci(D.ci.reference==""&D.ci.metric=="group_certified_compression_rate",:);
for mo=1:2
 V=C(C.model==models(mo),:);A=V(V.scheme=="family_stratified",:);B=V(V.scheme=="unstratified",:);
 keyA=A.method+"|"+A.summary;keyB=B.method+"|"+B.summary;[ok,ix]=ismember(keyA,keyB);assert(all(ok));B=B(ix,:);
 plot(a(6),A.ci_high-A.ci_low,B.ci_high-B.ci_low,'o','MarkerSize',4,'DisplayName',models(mo));
end
lim=max([a(6).XLim a(6).YLim]);plot(a(6),[0 lim],[0 lim],':','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(a(6),'Family-stratified interval width');ylabel(a(6),'Unstratified interval width');legend(a(6),'Location','best','Box','off');panel(a(6),'f','Block-sampling sensitivity');
modes=["axis","joint8","axis_anchor16","joint8_anchor16"];
for mo=1:2,for j=1:2,for k=1:4
 method=["PCA","response_POD"];method=method(j);[col,~]=style(method);mk='s';if mo==2,mk='o';end
 V=D.loo(D.loo.model==models(mo)&D.loo.method==method&D.loo.summary==modes(k),:);assert(height(V)==17);
 x=(j-1)*4+k+(mo-1.5)*.18;
 for h=1:2
  field="group_certified_compression_rate";if h==2,field="weighted_median_payload";end
  fullRow=S(S.model==models(mo)&S.method==method&S.summary==modes(k)&S.analysis=="m3_primary",:);
  delta=V.(field)-fullRow.(field);plot(a(h+6),[x x],[min(delta) max(delta)],'-','Color',col,'LineWidth',1.2);
  plot(a(h+6),repmat(x,height(V),1),delta,mk,'Color',col,'MarkerSize',3);
 end
end,end,end
for h=7:8,set(a(h),'XTick',1:8,'XTickLabel',{'P/A','P/J','P/A+','P/J+','R/A','R/J','R/A+','R/J+'},'XTickLabelRotation',45);yline(a(h),0,':');xlim(a(h),[.6 8.4]);end
panel(a(7),'g','Leave one complete block out');panel(a(8),'h','Payload sensitivity to each block');ylabel(a(7),'Change in group acceptance');ylabel(a(8),'Change in weighted median payload');
caption="Predeclared sensitivity and numerical checks. (a,b) Acceptance versus the common field/control tolerance for joint8_anchor16. (c,d) Median ranks reselected at m = 5 are distinguished from the original primary m = 3 ranks. (e) Recorded numerical root budgets over all prescribed ranks for the fixed POD joint8_anchor16 recipe, without treating those rows as independent experimental samples. (f) Widths of the paired complete-block bootstrap intervals under family-stratified and unstratified resampling for all 16 method combinations. (g,h) All 17 leave-one-block-out descriptive changes per combination, including the full observed minimum-to-maximum span. Squares indicate multistation recovery; circles indicate the single-interface comparator. P/R denote PCA/POD, A/J axis/joint8, and + the 16 anchors. Leave-one-out changes are sensitivity summaries, not an additional tuning step. The sampling analyses describe the existing archive blocks.";
item=ff_export(f,out,"S01_sensitivity_numerics",caption,"Sensitivity views preserve the frozen tolerance grid, exponent-specific labels, both bootstrap schemes and all 272 leave-one-block-out cases.","P1m5; numerical verification",struct('tolerance',T,'m5_ranks',M,'numerics',D.verify,'confidence',C,'leave_one_out',D.loo));
end
function item=fields(D,out)
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];
[f,a]=canvas(17,[3 3]);rows={};memberRows={};O=D.observations;
for j=1:3
 q=D.base(D.base.record_id==ids(j),:);assert(height(q)==1);
 p=fullfile(D.stage,'cache','cases',D.runLabel,'multilevel54',q.fold_id,'test',ids(j)+".mat");z=load(p,'result');assert(string(z.result.record_id)==ids(j));
 assert(string(z.result.cache_key)==string(D.execution.cache_key),'FF:CacheMismatch','Representative cache does not match execution identity.');
 methodIndex=find(string(D.cfg.basis_methods)=="response_POD");modeIndex=find(string(D.cfg.summary_modes)=="joint8_anchor16");V=z.result.selected_fields{methodIndex,modeIndex};
 truthPath=fullfile(D.stage,'cache','truth','multilevel54',ids(j)+".mat");z0=load(truthPath,'full');J=z0.full.J(:,1);
 assert(string(z0.full.source_sha256)==string(z.result.source_sha256));assert(numel(J)==height(O));
 if ~D.layout_only
  operatorPath=fullfile(D.stage,'mechanics','multistation_operator_midpoint.mat');
  operatorHash=string(ff_hash(operatorPath));
  cacheHash=string(z0.full.H_sha256);
  if cacheHash~=operatorHash
   cacheHash=pairedOperatorIdentity(operatorPath,operatorHash,cacheHash,string(D.execution.cache_key));
  end
  expected=string(z.result.source_sha256)+":"+cacheHash+":"+string(D.execution.cache_key);
  assert(string(z0.full.cache_key)==expected,'FF:TruthCacheMismatch','Scorer cache is not tied to the frozen source/operator/dependency.');
 end
 assert(max(max(V.lower(:,1)-J,J-V.upper(:,1)))/max(J)<=1e-8);
 index=(1:numel(J))';peak=max(J);member=O.Member;u=unique(member);maxJ=zeros(size(u));maxLo=maxJ;maxHi=maxJ;inner=false(size(u));outer=inner;
 for k=1:numel(u),ix=member==u(k);maxJ(k)=max(J(ix));maxLo(k)=max(V.lower(ix,1));maxHi(k)=max(V.upper(ix,1));inner(k)=any(V.inner(ix,1));outer(k)=any(V.outer(ix,1));end
 geometry=ff_member_geometry(D);[ok,ix]=ismember(u,geometry.Member);assert(all(ok));geometry=geometry(ix,:);
 draw_tower(a((j-1)*3+1),geometry,maxJ/peak,[]);
 title(a((j-1)*3+1),{sprintf('%c  %s',char(96+(j-1)*3+1),ids(j)),sprintf('Selected rank %d / 54',V.rank)},'FontWeight','bold','FontSize',9);
 plot(a((j-1)*3+2),u,maxJ/peak,'-','Color',[.15 .15 .15],'LineWidth',1.1,'DisplayName','FULL');
 plot(a((j-1)*3+2),u,maxLo/peak,'--','Color',[0 .447 .698],'DisplayName','Lower');plot(a((j-1)*3+2),u,maxHi/peak,'-','Color',[0 .620 .451],'DisplayName','Upper');
 xlabel(a((j-1)*3+2),'Physical member index');ylabel(a((j-1)*3+2),'Member maximum / full-field peak');panel(a((j-1)*3+2),char(96+(j-1)*3+2),'Certified field envelope');
 cat=zeros(size(u));cat(outer)=1;cat(inner)=2;draw_tower(a((j-1)*3+3),geometry,cat,[.83 .83 .83;.9 .65 .15;0 .620 .451]);panel(a((j-1)*3+3),char(96+(j-1)*3+3),'Inner / outer near-critical sets');
 if j==1,legend(a(2),'Location','best','Box','off','FontSize',7.5);end
 rows{end+1}=table(repmat(ids(j),numel(J),1),index,member,O.End_1I_2J,O.Angle_deg,J,V.predJ(:,1),V.lower(:,1),V.upper(:,1),V.inner(:,1),V.outer(:,1), ...
  'VariableNames',{'record_id','point_index','Member','End','Angle_deg','J_full','J_pred','lower','upper','inner','outer'});
 memberRows{end+1}=table(repmat(ids(j),numel(u),1),u,maxJ,maxLo,maxHi,maxJ/peak,maxLo/peak,maxHi/peak,inner,outer, ...
  'VariableNames',{'record_id','Member','J_full_member_max','lower_member_max','upper_member_max','J_full_normalized','lower_normalized','upper_normalized','contains_inner','contains_outer'});
end
caption="Formal field certificates for the three records specified before testing, using multistation POD with joint8_anchor16 and the m = 3-selected rank. Each row corresponds to the stated record. Left: maximum full-reference J over the two ends and 12 circumference angles of each of the 224 physical members, normalized by the record's full-field peak. Centre: maxima of the pointwise lower and upper bounds over each member, surrounding its full-reference maximum. Right: members containing at least one point in the certified inner set (green) or outer set only (ochre); grey members contain neither. The 3D geometry is plotted as genuine vector line segments in an oblique view. These are spatial aggregations for display, not additional independent samples. FULL-selected records remain visible with their actual selected rank.";
item=ff_export(f,out,"F08_spatial_certificates",caption,"The fixed three record IDs are retained irrespective of their selected rank or compression outcome.","P1; engineering field interpretation",struct('points',vertcat(rows{:}),'members',vertcat(memberRows{:})));
end
function G=ff_member_geometry(D)
p=fullfile(D.stage,'mechanics','physical_member_geometry_224.csv');R=ff_read(p);
G=R(:,{'Member','XI_m','YI_m','ZI_m','XJ_m','YJ_m','ZJ_m'});G.Properties.VariableNames={'Member','x1','y1','z1','x2','y2','z2'};assert(height(G)==224);
end
function draw_tower(ax,G,v,map)
if isempty(map),map=parula(64);ix=max(1,min(64,1+floor(63*v)));else,ix=v+1;end
phi=deg2rad(28);for j=1:height(G)
 x=[G.x1(j) G.x2(j)];y=[G.y1(j) G.y2(j)];z=[G.z1(j) G.z2(j)];xp=x*cos(phi)-y*sin(phi);yp=z;
 plot(ax,xp,yp,'-','Color',map(ix(j),:),'LineWidth',1.15);
end
axis(ax,'equal');xlabel(ax,'Horizontal projection (m)');ylabel(ax,'Elevation (m)');
if size(map,1)>3
 for k=1:size(map,1)
  y0=(k-1)*81.9/size(map,1);y1=k*81.9/size(map,1);
  patch(ax,[12 14.5 14.5 12],[y0 y0 y1 y1],map(k,:),'EdgeColor','none');
 end
 for t=[0 .5 1],text(ax,16,81.9*t,sprintf('%.1g',t),'FontSize',8.5,'VerticalAlignment','middle');end
 text(ax,13.25,86,'J / peak','HorizontalAlignment','center','FontSize',8.5);xlim(ax,[-12 22]);
else,xlim(ax,[-12 12]);end
ylim(ax,[-2 88]);
end
function [f,a]=canvas(h,n)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18 h],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8.5,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8.5, ...
 'DefaultLineLineWidth',1.2,'DefaultAxesTickLabelInterpreter','none','DefaultTextInterpreter','none','DefaultLegendInterpreter','none');
t=tiledlayout(f,n(1),n(2),'TileSpacing','compact','Padding','compact');a=gobjects(prod(n),1);
for j=1:numel(a),a(j)=nexttile(t);hold(a(j),'on');box(a(j),'off');a(j).LineWidth=.7;a(j).TickDir='out';end
if isappdata(0,'FF_LAYOUT_ONLY')&&getappdata(0,'FF_LAYOUT_ONLY')
 t.OuterPosition=[0 .04 1 .96];
 annotation(f,'textbox',[.26 .002 .48 .04],'String','SYNTHETIC LAYOUT ONLY','EdgeColor','none','Color',[.7 .15 .15],'FontName','Times New Roman','FontSize',9,'HorizontalAlignment','center','VerticalAlignment','bottom','Margin',0,'Interpreter','none');
end
end
function panel(ax,letter,name)
title(ax,sprintf('%s  %s',letter,name),'FontWeight','bold','FontSize',9,'Interpreter','none');
end
function [c,m]=style(name)
if name=="PCA",c=[.835 .369 0];m='o';else,c=[0 .447 .698];m='s';end
end
function y=transform(x)
y=log10(1+max(0,x)/.05);
end
function error_ticks(ax,which)
v=[0 .01 .05 .2 1 5 20 100 500];tick=transform(v);labels=cellstr(compose('%.3g',v));
if contains(which,'x'),keep=v~=.01;set(ax,'XTick',tick(keep),'XTickLabel',labels(keep));end
if contains(which,'y'),set(ax,'YTick',tick,'YTickLabel',labels);end
end
function rectmap(ax,M,map,width)
for r=1:size(M,1),for c=1:size(M,2),patch(ax,c+[-width width width -width],r+[-width -width width width],map(M(r,c),:),'EdgeColor','w','LineWidth',.3);end,end
axis(ax,'tight');
end
function ci_horizontal(ax,estimate,low,high,y,col,mk)
plot(ax,[low high],[y y],'-','Color',col,'LineWidth',1.2);plot(ax,estimate,y,mk,'Color',col,'MarkerSize',4);plot(ax,[low low],y+[-.04 .04],'-','Color',col);plot(ax,[high high],y+[-.04 .04],'-','Color',col);
end

function key=pairedOperatorIdentity(path,fileDigest,key,formalKey)
assert(fileDigest=="e8349f15ec3bdad36fc0ed96347077b645bf6f22f36074923729d6b05f22238c" && ...
 key=="24f97dc2d6d1c263c326bf858e8a56cf8bd3e3a974a66401d5d1864d000ec383" && ...
 formalKey=="9544a46e256393a8ec8f1619f541c30ebee1a86d39330be3d460522af195b88c", ...
 'The operator and truth cache do not form a recognized pair.');
op=load(path,'H');
assert(isa(op.H,'double') && isreal(op.H) && isequal(size(op.H),[5376 54]) && all(isfinite(op.H),'all'));
[~,~,endian]=computer;
if endian=='B',op.H=swapbytes(op.H);end
hasher=java.security.MessageDigest.getInstance('SHA-256');
hasher.update(typecast(op.H(:),'int8'));
digest=lower(reshape(dec2hex(typecast(hasher.digest(),'uint8'),2).',1,[]));
assert(strcmp(digest,'28e4cd047a931c02c4b181cce622e969d9325771ffc58cdbd830ecad772ab8c7'), ...
 'The column-major double-precision recovery operator does not match the truth cache.');
end
