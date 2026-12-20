function plot_exact_sets
here=fileparts(mfilename('fullpath'));out=fullfile(here,'results');
T=readtable(fullfile(out,'exact_set_summary.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
assert(height(T)==32 && all(T.records==336) && isequal(unique(T.m)',[3 5]));
assert(all(T.inner_false_positives==0 & T.outer_false_negatives==0));
assert(all(T.maximum_added_points>=0 & T.maximum_added_points<=1));
assert(all(T.records_with_larger_inner==T.total_added_points));
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultAxesLineWidth',.65, ...
 'defaultTextInterpreter','none','defaultLegendInterpreter','none');
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 14.5]);
t=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');blue=[0 .447 .698];orange=[.835 .369 0];green=[0 .62 .45];
ax=nexttile(t);hold(ax,'on');
plot(ax,[5 20],[1 1],'-o','Color',blue,'MarkerFaceColor','w','LineWidth',1.6,'MarkerSize',4,'DisplayName','Demand interval');
plot(ax,[4 4],[2 2],'-o','Color',blue,'MarkerFaceColor','w','LineWidth',1.6,'MarkerSize',4,'HandleVisibility','off');
xline(ax,19,'--','Color',orange,'LineWidth',1,'DisplayName','Global upper threshold');
plot(ax,3.8,1,'>','Color',green,'MarkerFaceColor',green,'MarkerSize',6,'DisplayName','Competitor threshold for 1');
set(ax,'YDir','reverse','YTick',[1 2],'YTickLabel',{'Position 1','Position 2'},'YLim',[.6 2.9],'XLim',[0 22]);
xlabel(ax,'Demand rate (constructed units)');title(ax,'a   Self-competition in a two-point box','FontWeight','bold');
text(ax,7,1.2,'[5,20]','FontSize',8);text(ax,5,2,'[4,4]','FontSize',8);
legend(ax,'Location','south','FontSize',7,'Box','off');box(ax,'off');
ax=nexttile(t);hold(ax,'on');
u=[linspace(5,5/.95,20),linspace(5/.95+eps(5/.95)*4,25,120)];old=5>=.95*u;exact=true(size(u));
plot(ax,u,double(exact),'-','Color',blue,'LineWidth',1.3,'DisplayName','Exact competitor condition');
stairs(ax,u,double(old),'--','Color',orange,'LineWidth',1.3,'DisplayName','Global-peak sufficient condition');
set(ax,'XLim',[5 25],'YLim',[-.08 1.25],'YTick',[0 1],'YTickLabel',{'Excluded','Included'});
xlabel(ax,'Upper endpoint of position 1');ylabel(ax,'Guaranteed membership');
title(ax,'b   Only the competing point matters','FontWeight','bold');
legend(ax,'Location','east','FontSize',7,'Box','off');box(ax,'off');
names=["axis","joint8","axis_anchor16","joint8_anchor16"];
labels=["PCA A","PCA J","PCA A+","PCA J+","POD A","POD J","POD A+","POD J+"];
methods=[repmat("PCA",1,4),repmat("response_POD",1,4)];summaries=[names names];
for mi=1:2
 ax=nexttile(t);hold(ax,'on');model="multilevel54";letter='c';heading='Multistation selected intervals';
 if mi==2,model="single6";letter='d';heading='Single-interface selected intervals';end
 h=gobjects(2,1);
 for i=1:8
  a=T(T.model==model&T.method==methods(i)&T.summary==summaries(i)&T.m==3,:);
  b=T(T.model==model&T.method==methods(i)&T.summary==summaries(i)&T.m==5,:);
  assert(height(a)==1&&height(b)==1);
  plot(ax,[a.records_with_larger_inner b.records_with_larger_inner],[i i],'-','Color',[.7 .7 .7],'LineWidth',.8,'HandleVisibility','off');
  h(1)=plot(ax,a.records_with_larger_inner,i,'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',4);
  h(2)=plot(ax,b.records_with_larger_inner,i,'s','Color',orange,'MarkerFaceColor','w','MarkerSize',4);
 end
 set(ax,'YDir','reverse','YTick',1:8,'YTickLabel',labels,'YLim',[.5 8.5],'XLim',[0 336],'XTick',[0 100 200 300]);
 xlabel(ax,'Records gaining one guaranteed point');title(ax,[letter '   ' heading],'FontWeight','bold');
 legend(ax,h,{'m = 3','m = 5'},'Location','southeast','FontSize',7,'Box','off');grid(ax,'on');ax.GridAlpha=.12;box(ax,'off');
end
drawnow;stem=fullfile(out,'Fig_S_exact_nearcritical_sets');
savefig(f,[stem '.fig']);print(f,[stem '.svg'],'-dsvg');exportgraphics(f,[stem '.pdf'],'ContentType','vector');exportgraphics(f,[stem '.png'],'Resolution',240);close(f);
writetable(table(u',old',exact','VariableNames',{'upper_endpoint_1','former_sufficient_membership','exact_membership'}),fullfile(out,'constructed_set_example.csv'));
end
