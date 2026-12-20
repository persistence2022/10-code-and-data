function plot_orientation()
out=fileparts(mfilename('fullpath'));set(groot,'defaultAxesFontName','Times New Roman', ...
 'defaultTextFontName','Times New Roman','defaultAxesFontSize',8.5,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.25);
D=readtable(fullfile(out,'orientation_metrics.csv'),'TextType','string');
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];labels=["1.2 / 12","2.4A / 14","6.4 / 22"];
recoveries=["single_interface","midpoint_multistation"];colors=[0 .447 .698;.902 .624 0;0 .620 .451];styles={'-','--'};markers={'o','s'};
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 13.8]);tl=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for rec=1:2
 for metric=1:3
  panel=(rec-1)*3+metric;ax=nexttile(tl);hold(ax,'on');
  if metric<=2
   for k=1:3,for mm=1:2
    m=1+2*mm;s=D(D.record_id==ids(k) & D.recovery==recoveries(rec) & D.m==m,:);s=sortrows(s,'angle_deg');
    if metric==1,y=100*s.relative_Linf_field_change;else,y=s.peak_ratio_to_0deg;end
    h=plot(ax,s.angle_deg,y,'Color',colors(k,:),'LineStyle',styles{mm},'Marker',markers{mm},'MarkerSize',3.8);
    if mm==1,h.DisplayName=labels(k);else,h.HandleVisibility='off';end
   end,end
   xlim(ax,[0 45]);xticks(ax,[0 22.5 45]);xlabel(ax,'Applied load rotation (deg)');box(ax,'off');
   if metric==1
    ylabel(ax,'Field change from 0 deg (%)');ylim(ax,[0 1.08*max(100*D.relative_Linf_field_change)]);
   else
    ylabel(ax,'Peak ratio to 0 deg');yy=[min(D.peak_ratio_to_0deg),max(D.peak_ratio_to_0deg)];gap=.1*diff(yy);ylim(ax,yy+[-gap gap]);
    yline(ax,1,':','Color',[.5 .5 .5],'HandleVisibility','off');
   end
   if panel==1
    plot(ax,nan,nan,'k-o','MarkerSize',3.8,'DisplayName','{\it m} = 3');plot(ax,nan,nan,'k--s','MarkerSize',3.8,'DisplayName','{\it m} = 5');
    lg=legend(ax,'NumColumns',5,'Box','off','FontSize',8);lg.Layout.Tile='north';
   end
  else
   angles=[0 22.5 45];
   for k=1:3,for a=1:3
    s=D(D.record_id==ids(k) & D.recovery==recoveries(rec) & D.angle_deg==angles(a),:);s=sortrows(s,'m');
    changed=any(s.selected_member~=s.baseline_selected_member);
    if changed,color=[1 .93 .76];else,color=[.94 .95 .96];end
    rectangle(ax,'Position',[a-.48,k-.47,.96,.94],'FaceColor',color,'EdgeColor','w','LineWidth',1);
    text(ax,a,k,sprintf('%d / %d',s.selected_member(1),s.selected_member(2)), ...
     'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',8.5,'Color',[.1 .1 .1]);
   end,end
   xlim(ax,[.5 3.5]);ylim(ax,[.5 3.5]);ax.YDir='reverse';xticks(ax,1:3);xticklabels(ax,{'0','22.5','45'});
   yticks(ax,1:3);yticklabels(ax,labels);xlabel(ax,'Applied load rotation (deg)');ylabel(ax,'DLC / wind speed (m s^{-1})');box(ax,'off');
  end
  titles={'a  Single-interface field','b  Single-interface peak','c  Controlling members', ...
   'd  Multi-station field','e  Multi-station peak','f  Controlling members'};
  if metric==3,title(ax,{titles{panel},'{\it m} = 3 / {\it m} = 5'},'FontSize',8.5,'FontWeight','bold');else,title(ax,titles{panel},'FontSize',8.5,'FontWeight','bold');end
 end
end
base='Fig_O1_orientation_sensitivity';savefig(fig,fullfile(out,base+".fig"));print(fig,fullfile(out,base+".svg"),'-dsvg');
exportgraphics(fig,fullfile(out,base+".pdf"),'ContentType','vector');exportgraphics(fig,fullfile(out,base+".png"),'Resolution',180);close(fig);
end
