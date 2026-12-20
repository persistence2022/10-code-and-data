function draw_matched_rank_mechanism()
here=fileparts(mfilename('fullpath'));out=fullfile(here,'figure');if ~isfolder(out),mkdir(out);end
S=readtable(fullfile(here,'results','exponent_rank_confound_summary.csv'),'Delimiter',',','TextType','string');
R=readtable(fullfile(here,'results','exponent_rank_confound_records.csv'),'Delimiter',',','TextType','string');
C=readtable(fullfile(here,'results','same_rank_information_order.csv'),'Delimiter',',','TextType','string');
assert(height(S)==16 && height(R)==5376 && height(C)==40);
assert(all(S.records==336 & S.groups==102) && numel(unique(R.record_id))==336);
assert(all(C.prediction_identical_rows==C.matched_rows) && sum(C.matched_rows)==147840);
assert(all(C.field_bound_violations==0 & C.control_bound_violations==0 & C.peak_interval_violations==0 & C.set_cardinality_violations==0));
names=["axis","joint8","axis_anchor16","joint8_anchor16"];labels={'Axis','Joint','Anchor','Joint + anchor'};
blue=[0 .447 .698];orange=[.835 .369 0];green=[0 .60 .50];purple=[.65 .38 .67];cols=[blue;orange;green;purple];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 17.8],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',8,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',8);
t=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
sub=S(S.model=="multilevel54",:);data=cell(0,1);
for k=1:2
 ax=nexttile(t);hold(ax,'on');
 for j=1:2
  method=["PCA","response_POD"];V=sub(sub.method==method(j),:);[~,ii]=ismember(names,V.summary);V=V(ii,:);
  if k==1,y=100*V.m5_fixed_axis_rank_group_certification;else,y=100*V.m5_own_m3_rank_group_certification;end
  methodColors=[orange;blue];plot(ax,1:4,y,'-o','Color',methodColors(j,:),'LineWidth',1.1,'MarkerFaceColor',methodColors(j,:),'MarkerSize',3.8);
  for q=1:4
   offset=5.5;if j==2,offset=-7.0;end
   text(ax,q,y(q)+offset,sprintf('%.4f',y(q)),'Color',methodColors(j,:),'HorizontalAlignment','center','FontSize',7.3);
  end
 end
 set(ax,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',18,'YLim',[0 100],'YTick',0:25:100,'XLim',[.7 4.3]);ylabel(ax,'m = 5 group certification (%)');
 if k==1,title(ax,'a  At axis-selected dimensions','FontWeight','bold');else,title(ax,"b  At each interface's selected dimensions",'FontWeight','bold');end
 if k==1,legend(ax,{'PCA','Response-POD'},'Location','southwest','Box','off','FontSize',7.5);end
 box(ax,'off');grid(ax,'on');ax.GridAlpha=.12;
end
ax=nexttile(t);hold(ax,'on');V=sub(sub.method=="response_POD",:);[~,ii]=ismember(names,V.summary);V=V(ii,:);
plot(ax,1:4,V.mean_own_m3_rank,'-o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4,'LineWidth',1.1);
plot(ax,1:4,V.mean_own_m5_rank,'--s','Color',orange,'MarkerFaceColor',orange,'MarkerSize',4,'LineWidth',1.1);
for i=1:4,text(ax,i,V.mean_own_m3_rank(i)+(.15*ismember(i,[1 3])-.20*ismember(i,[2 4])),sprintf('%.4f',V.mean_own_m3_rank(i)),'HorizontalAlignment','center','Color',blue,'FontSize',7.3);text(ax,i,V.mean_own_m5_rank(i)+.19,sprintf('%.4f',V.mean_own_m5_rank(i)),'HorizontalAlignment','center','Color',orange,'FontSize',7.3);end
set(ax,'XTick',1:4,'XTickLabel',labels,'XTickLabelRotation',18,'YLim',[6.6 9.7],'XLim',[.7 4.3]);ylabel(ax,'Mean selected dimension');title(ax,'c  Selected dimensions for response-POD','FontWeight','bold');legend(ax,{'Selected at m = 3','Reselected at m = 5'},'Location','southwest','Box','off','FontSize',7.3);box(ax,'off');grid(ax,'on');ax.GridAlpha=.12;
ax=nexttile(t);hold(ax,'on');P=R(R.model=="multilevel54"&R.method=="response_POD",:);mx=max(P.rank_reduction);edges=-.5:1:(mx+.5);histRows=cell(0,1);
for j=2:4
 V=P(P.summary==names(j),:);h=histcounts(V.rank_reduction,edges);plot(ax,0:mx,h,'-o','Color',cols(j,:),'MarkerSize',3,'LineWidth',1.0);
 for a=1:numel(h),histRows{end+1}=struct('summary',names(j),'rank_reduction',a-1,'records',h(a));end
end
set(ax,'XTick',0:2:mx,'YLim',[0 336],'XLim',[-.25 mx+.25]);ylabel(ax,'Trajectories');xlabel(ax,'Axis dimension - enhanced dimension');title(ax,'d  Dimension savings across 336 trajectories','FontWeight','bold');legend(ax,labels(2:4),'Location','northeast','Box','off','FontSize',7.3);box(ax,'off');grid(ax,'on');ax.GridAlpha=.12;
ax=nexttile(t);hold(ax,'on');V=P(P.summary=="joint8_anchor16",:);N=zeros(2);for i=1:height(V),N(1+V.m5_fixed_axis_rank_certified(i),1+V.m5_own_m3_rank_certified(i))=N(1+V.m5_fixed_axis_rank_certified(i),1+V.m5_own_m3_rank_certified(i))+1;end
for i=1:2,for j=1:2
 c=[.95 .96 .97];if i==2&&j==1,c=[.98 .82 .70];elseif i==2&&j==2,c=[.72 .86 .92];end
 rectangle(ax,'Position',[j-.45 i-.45 .9 .9],'FaceColor',c,'EdgeColor','w');
 text(ax,j,i,sprintf('%d',N(i,j)),'HorizontalAlignment','center','FontSize',13,'FontWeight','bold');
end,end
set(ax,'XLim',[.4 2.6],'YLim',[.4 2.6],'XTick',[1 2],'XTickLabel',{'Not certified','Certified'},'YTick',[1 2],'YTickLabel',{'Not certified','Certified'},'YDir','reverse');xlabel(ax,'At own selected dimension');ylabel(ax,'At common axis-selected dimension');title(ax,'e  Certification after dimension reduction','FontWeight','bold');axis(ax,'square');box(ax,'off');
ax=nexttile(t);hold(ax,'on');A=P(P.summary=="axis",:);[ok,ii]=ismember(V.record_id,A.record_id);assert(all(ok));A=A(ii,:);
x=100*A.m5_fixed_axis_rank_field_bound;y=100*V.m5_fixed_axis_rank_field_bound;
assert(all(y<=x+1e-8));assert(isequal(A.m5_fixed_axis_rank_field_error,V.m5_fixed_axis_rank_field_error));lim=1.06*max(x);
plot(ax,[0 lim],[0 lim],'-','Color',[.45 .45 .45],'LineWidth',.8);plot(ax,[0 lim],[5 5],'--','Color',orange,'LineWidth',.8);scatter(ax,x,y,9,blue,'filled');
set(ax,'XLim',[0 lim],'YLim',[0 lim]);axis(ax,'square');xlabel(ax,'Axis field bound (%)');ylabel(ax,'Joint + anchor field bound (%)');title(ax,'f  Same prediction; contracted field bounds','FontWeight','bold');box(ax,'off');
text(ax,.04*lim,.91*lim,'336 matched trajectories','FontSize',7.3);text(ax,.04*lim,.81*lim,'Unchanged prediction errors','FontSize',7.3);
writetable(S,fullfile(out,'Fig_R_information_rank_mechanism_summary.csv'));writetable(R,fullfile(out,'Fig_R_information_rank_mechanism_records.csv'));writetable(struct2table([histRows{:}]),fullfile(out,'Fig_R_information_rank_mechanism_histogram.csv'));
writetable(array2table(N,'VariableNames',{'own_not_certified','own_certified'}),fullfile(out,'Fig_R_information_rank_mechanism_transition.csv'));
writetable(table(V.record_id,x,y,A.m5_fixed_axis_rank_field_error,V.m5_fixed_axis_rank_field_error,'VariableNames',{'record_id','axis_field_bound_percent','enhanced_field_bound_percent','axis_actual_field_error','enhanced_actual_field_error'}),fullfile(out,'Fig_R_information_rank_mechanism_scatter.csv'));
base=fullfile(out,'Fig_R_information_rank_mechanism');savefig(f,[base '.fig']);print(f,[base '.svg'],'-dsvg');exportgraphics(f,[base '.pdf'],'ContentType','vector');exportgraphics(f,[base '.png'],'Resolution',300);close(f);
fprintf('Exported Fig_R: 180 x 178 mm, native FIG and vector SVG/PDF.\n');
end
