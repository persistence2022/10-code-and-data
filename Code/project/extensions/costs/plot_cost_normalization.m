function plot_cost_normalization
here=fileparts(mfilename('fullpath'));out=fullfile(here,'results');
S=readtable(fullfile(out,'cost_summary.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
C=readtable(fullfile(out,'cost_cross_model_pairs.csv'),'Delimiter',',','TextType','string','VariableNamingRule','preserve');
assert(height(S)==20 && all(S.records==336 & S.groups==102 & S.blocks==17));
assert(height(C)==3360 && numel(unique(C.record_id))==336);
assert(all(C.bytes_single>0 & C.bytes_multi>0) && all(isfinite(C.multi_to_single_bytes)));
assert(max(abs(C.bytes_multi./C.bytes_single-C.multi_to_single_bytes))<1e-10);
names=["axis","joint8","axis_anchor16","joint8_anchor16"];
labels=["PCA A","PCA J","PCA A+","PCA J+","POD A","POD J","POD A+","POD J+"];
methods=[repmat("PCA",1,4),repmat("response_POD",1,4)];interfaces=[names,names];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',8,'defaultTextFontSize',8,'defaultAxesLineWidth',.65, ...
 'defaultTextInterpreter','none','defaultLegendInterpreter','none');
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 15.5]);
t=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(t);mat=zeros(8,3);
for j=1:8
 z=S(S.model=="multilevel54"&S.method==methods(j)&S.interface==interfaces(j),:);assert(height(z)==1);
 mat(j,:)=[z.ratio_FULL_median z.ratio_structural48_median z.ratio_ZIP_median];
end
matrixplot(ax,mat,labels,["FULL54","Response48","ZIP54"]);title(ax,'a   Multistation packet / baseline','FontWeight','bold');
ax=nexttile(t);mat=zeros(8,2);
for j=1:8
 z=S(S.model=="single6"&S.method==methods(j)&S.interface==interfaces(j),:);
 mat(j,:)=[z.ratio_FULL_median z.ratio_ZIP_median];
end
matrixplot(ax,mat,labels,["FULL6","ZIP6"]);title(ax,'b   Single-interface packet / baseline','FontWeight','bold');
ax=nexttile(t);hold(ax,'on');
v=C(C.method=="response_POD"&C.interface=="axis",:);
col=[0 .447 .698;.835 .369 0;0 .62 .45];marks={'o','s','^'};families=unique(v.family);handles=gobjects(numel(families),1);
for j=1:numel(families)
 q=v(v.family==families(j),:);
 handles(j)=scatter(ax,q.bytes_single/1000,q.bytes_multi/1000,15,col(j,:),marks{j},'LineWidth',.6);
end
lims=[30 1800];plot(ax,lims,lims,':','Color',[.35 .35 .35],'LineWidth',.8,'HandleVisibility','off');
set(ax,'XScale','log','YScale','log','XLim',lims,'YLim',lims,'XTick',[50 100 300 1000],'YTick',[50 100 300 1000], ...
 'XTickLabel',{'50','100','300','1000'},'YTickLabel',{'50','100','300','1000'});box(ax,'off');grid(ax,'on');ax.GridAlpha=.12;
xlabel(ax,'Single-interface packet (kB)');ylabel(ax,'Multistation packet (kB)');
title(ax,'c   Matched records with POD axis','FontWeight','bold');
legend(ax,handles,"DLC "+families,'Location','northwest','FontSize',7,'Box','off');
ax.XMinorGrid='off';ax.YMinorGrid='off';ax.XMinorTick='off';ax.YMinorTick='off';
ax=nexttile(t);hold(ax,'on');
allk=[names,"energy_only"];colors=[0 .447 .698;.835 .369 0;0 .62 .45;.8 .47 .65;.35 .35 .35];styles={'-','--','-.',':','-'};
handles=gobjects(5,1);
for j=1:5
 q=C(C.method=="response_POD"&C.interface==allk(j),:);
 [g,gn]=findgroups(q.group_id);ng=accumarray(g,1);w=1./ng(g)/numel(gn);
 [x,ix]=sort(q.multi_to_single_bytes);y=cumsum(w(ix));
 handles(j)=stairs(ax,[x(1);x],[0;y],'Color',colors(j,:),'LineStyle',styles{j},'LineWidth',1.1);
end
xline(ax,1,':','Color',[.25 .25 .25],'HandleVisibility','off');
set(ax,'XLim',[.5 3.2],'YLim',[0 1],'XTick',[.5 1 1.5 2 2.5 3],'YTick',[0 .25 .5 .75 1]);
xlabel(ax,'Multistation / single-interface bytes');ylabel(ax,'Group-weighted cumulative fraction');
title(ax,'d   Paired absolute cost distributions','FontWeight','bold');box(ax,'off');grid(ax,'on');ax.GridAlpha=.12;
legend(ax,handles,{'Axis','Joint8','Axis + anchors','Joint8 + anchors','Energy-only'}, ...
 'Location','southeast','FontSize',7,'Box','off');
subtitle(t,'Group-equal medians in a,b; unchanged m = 3 ranks and shared-basis allocation','FontName','Times New Roman','FontSize',8,'Interpreter','none');
drawnow;
stem=fullfile(out,'Fig_R_cost_normalization');
savefig(f,[stem '.fig']);print(f,[stem '.svg'],'-dsvg');
exportgraphics(f,[stem '.pdf'],'ContentType','vector');exportgraphics(f,[stem '.png'],'Resolution',240);
close(f);
end
function matrixplot(ax,A,rows,columns)
hold(ax,'on');[nr,nc]=size(A);
for i=1:nr
 for j=1:nc
  v=min(A(i,j)/2.5,1);fill=[.96 .98 1]*(1-v)+[.22 .49 .69]*v;
  rectangle(ax,'Position',[j-.48 i-.46 .96 .92],'FaceColor',fill,'EdgeColor','w','LineWidth',.5);
  ink=[.08 .12 .16];if v>.65,ink=[1 1 1];end
  text(ax,j,i,sprintf('%.4f %%',100*A(i,j)),'HorizontalAlignment','center','Color',ink,'FontSize',8.2);
 end
end
set(ax,'YDir','reverse','XLim',[.5 nc+.5],'YLim',[.45 nr+.55], ...
 'YTick',1:nr,'YTickLabel',rows,'XTick',1:nc,'XTickLabel',columns, ...
 'TickLength',[0 0],'XAxisLocation','top','Box','off');
ax.XColor=[.2 .2 .2];ax.YColor=[.2 .2 .2];
end
