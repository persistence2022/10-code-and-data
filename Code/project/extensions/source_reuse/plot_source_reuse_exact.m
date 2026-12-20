function plot_source_reuse_exact
here=fileparts(mfilename('fullpath'));s2=fullfile(fileparts(fileparts(here)),'analysis');
addpath(s2);out=fullfile(here,'figures');if ~isfolder(out),mkdir(out);end
benchPath=fullfile(here,'executed','paired_source_benchmark.csv');
formalPath=fullfile(s2,'postprocess','results','evaluation','selected_records_primary_sensitivity.csv');
B=readtable(benchPath,'Delimiter',',','TextType','string');
T=readtable(formalPath,'Delimiter',',','TextType','string');
T=T(T.analysis=="m3_primary"&T.summary=="axis",:);
K=unique(B(:,{'record_id','model','method'}),'rows','stable');n=height(K);
old=zeros(n,1);fresh=old;speed=old;low=old;high=old;labels=strings(n,1);
for i=1:n
 b=B(B.record_id==K.record_id(i)&B.model==K.model(i)&B.method==K.method(i),:);
 old(i)=median(b.old_seconds);fresh(i)=median(b.reuse_seconds);speed(i)=old(i)/fresh(i);
 low(i)=min(b.speedup);high(i)=max(b.speedup);
 fam="1.2";if startsWith(K.record_id(i),"DLC24"),fam="2.4A";elseif startsWith(K.record_id(i),"DLC64"),fam="6.4";end
 dim="6";if K.model(i)=="multilevel54",dim="54";end
 met="PCA";if K.method(i)=="response_POD",met="POD";end
 labels(i)=fam+" / "+dim+" / "+met;
end
timings=[K table(old,fresh,speed,low,high,labels)];writetable(timings,fullfile(out,'source_reuse_timing_plot_data.csv'));
models=["single6","multilevel54"];methods=["PCA","response_POD"];
cap=zeros(4,3);capLabels=strings(4,1);sourceShare=cap;
row=0;
for mo=models
 for me=methods
  row=row+1;a=T(T.model==mo&T.method==me,:);
  [g,~]=findgroups(a.group_id);ng=accumarray(g,1);w=1./ng(g);w=w/sum(w);
  E=a.sequential_encoder_seconds;R=a.sequential_receiver_seconds;
  v=(E+R)./R;cap(row,:)=wquant(v,w,[.05 .5 .95]);sourceShare(row,:)=wquant(E./(E+R),w,[.05 .5 .95]);
  dim="6";if mo=="multilevel54",dim="54";end
  met=me;if me=="response_POD",met="POD";end
  capLabels(row)=dim+" / "+met;
 end
end
C=table(capLabels,cap(:,1),cap(:,2),cap(:,3),sourceShare(:,1),sourceShare(:,2),sourceShare(:,3), ...
 'VariableNames',{'model_method','ideal_speedup_p05','ideal_speedup_median','ideal_speedup_p95','encoder_share_p05','encoder_share_median','encoder_share_p95'});
writetable(C,fullfile(out,'screening_cost_ideal_upper_bound.csv'));
cfg=jsondecode(fileread(fullfile(s2,'config','analysis_config.json')));work=zeros(6,2);workLabels=strings(6,1);
for j=1:2
 if j==1,d=6;ranks=cfg.single6_ranks(:)';else,d=54;ranks=cfg.multilevel54_ranks(:)';end
 pairs=[];for k=ranks(ranks<d),pairs=union(pairs,k+1:2:d-1);end
 q=(j-1)*3+(1:3);
 work(q,:)=[d*sum(ranks<d),d;sum(d-ranks),d;6*sum(floor((d-ranks)/2)),6*numel(pairs)];
 workLabels(q)=["Transform / "+d;"Axis / "+d;"Joint / "+d];
end
writetable(table(workLabels,work(:,1),work(:,2),'VariableNames',{'module_dimension','old_histories','reused_histories'}),fullfile(out,'rainflow_work_counts.csv'));
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18 15.8]);
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',7.8, ...
 'DefaultAxesLineWidth',.6,'DefaultLineLineWidth',1,'PaperUnits','centimeters','PaperSize',[18 15.8],'PaperPosition',[0 0 18 15.8]);
blue=[0 .447 .698];orange=[.835 .369 0];grey=[.65 .65 .65];
t=tiledlayout(f,2,2,'TileSpacing','loose','Padding','compact');
ax=nexttile(t);hold(ax,'on');
for i=1:n,plot(ax,[old(i) fresh(i)],[i i],'-','Color',grey);end
p1=scatter(ax,old,1:n,16,orange,'o','filled');p2=scatter(ax,fresh,1:n,18,blue,'s','filled');
set(ax,'XScale','log','YDir','reverse','YTick',1:n,'YTickLabel',labels,'TickLabelInterpreter','none','YLim',[.4 n+.6]);
xlabel(ax,'Source time for all ranks (s)');title(ax,'a  Paired source computation','FontWeight','normal','HorizontalAlignment','left');
legend(ax,[p1 p2],{'Frozen','Reuse'},'Location','northwest','Box','off','FontSize',7);
ax=nexttile(t);hold(ax,'on');
for i=1:n,plot(ax,[low(i) high(i)],[i i],'-','Color',grey);end
scatter(ax,speed,1:n,18,blue,'filled');xline(ax,1,':','Color',grey);
set(ax,'YDir','reverse','YTick',1:n,'YTickLabel',labels,'TickLabelInterpreter','none','YLim',[.4 n+.6]);
xlabel(ax,'Source speedup');title(ax,'b  Three paired repetitions','FontWeight','normal','HorizontalAlignment','left');
xlim(ax,[0 8.8]);
ax=nexttile(t);bb=bar(ax,work,'grouped');bb(1).FaceColor=orange;bb(2).FaceColor=blue;
set(ax,'YScale','log','XTick',1:6,'XTickLabel',workLabels,'XTickLabelRotation',35,'TickLabelInterpreter','none');
ylim(ax,[1 3000]);
ylabel(ax,'Rainflow input histories');title(ax,'c  Removed repeated computations','FontWeight','normal','HorizontalAlignment','left');
legend(ax,{'Frozen','Reuse'},'Location','northwest','Box','off','FontSize',7);
ax=nexttile(t);hold(ax,'on');
for i=1:4,plot(ax,[cap(i,1) cap(i,3)],[i i],'-','Color',grey,'LineWidth',1.5);end
scatter(ax,cap(:,2),1:4,23,blue,'filled');xline(ax,1,':','Color',grey);
set(ax,'YDir','reverse','YTick',1:4,'YTickLabel',capLabels,'YLim',[.5 4.5]);
xlabel(ax,'Ideal screening speedup ceiling');title(ax,'d  Source-free cost upper bound','FontWeight','normal','HorizontalAlignment','left');
for ax=findall(f,'Type','axes')'
 grid(ax,'on');ax.XMinorGrid='off';ax.YMinorGrid='off';ax.GridAlpha=.1;box(ax,'off');
 ax.Title.Units='normalized';ax.Title.Position=[0 1.02 0];
end
stem=fullfile(out,'Fig_S_source_reuse');savefig(f,[stem '.fig']);
print(f,[stem '.svg'],'-dsvg','-painters');print(f,[stem '.pdf'],'-dpdf','-painters');print(f,[stem '.png'],'-dpng','-r300');close(f);
data=struct('actual_matlab',version,'width_mm',180,'height_mm',158, ...
 'timing_cases',12,'repeats',3,'timing_scope','full-rank source encoding only, preparation included', ...
 'packet_equivalence','132 unique real rank conditions, four repeated checks each; 41 fixture cases; 12 actual decoded comparisons', ...
 'upper_bound','(E_seq+R_seq)/R_seq per existing m3 axis-selected record; assumes source encoding costs zero; group-equal median and 5th-95th percentiles; analytical ceiling for the source-encoding component', ...
 'input_sha256',struct('paired_benchmark',fatigue.sha256(benchPath,'file'),'formal_selected',fatigue.sha256(formalPath,'file')), ...
 'plot_code_sha256',fatigue.sha256(mfilename('fullpath')+".m",'file'));
fatigue.writejson(fullfile(out,'figure_evidence.json'),data);
end
function q=wquant(v,w,p)
[v,ix]=sort(v);c=cumsum(w(ix));q=zeros(size(p));
for j=1:numel(p),q(j)=v(find(c>=p(j)-8*eps,1));end
end
