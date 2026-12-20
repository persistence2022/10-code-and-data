function plot_circumferential_sampling()
out=fileparts(mfilename('fullpath'));o=detectImportOptions(fullfile(out,'circumferential_global_metrics.csv'));
o=setvartype(o,{'record_id','model'},'string');D=readtable(fullfile(out,'circumferential_global_metrics.csv'),o);
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];names=["single_interface","midpoint_multistation"];ns=[12 24 48];
colors=[0 .447 .698;.902 .624 0;0 .62 .451];styles={':','-'};markers={'o','s','^'};
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',8,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.2);
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 14.5]);tl=tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
for mm=1:2,for panel=1:3
 ax=nexttile(tl);hold(ax,'on');m=1+2*mm;
 for ir=1:3,for im=1:2
  s=sortrows(D(D.record_id==ids(ir)&D.model==names(im)&D.m==m,:),'n_circumference');
  if panel==1,x=ns;y=100*(s.peak_ratio_to_12-1);
  elseif panel==2,x=1:2;y=100*s.maximum_member_field_change_from_previous_fraction(2:3);
  else,x=ns;y=100*(s.peak_rate(end)./s.peak_rate-1);end
  if im==1,face='w';else,face=colors(ir,:);end
  plot(ax,x,y,'Color',colors(ir,:),'LineStyle',styles{im},'Marker',markers{ir},'MarkerFaceColor',face,'MarkerSize',4,'HandleVisibility','off');
 end,end
 if panel==1
  xlabel(ax,'Circumference points per end');ylabel(ax,'Global peak increase over 12 points (%)');
  xticks(ax,ns);xlim(ax,[10 50]);
  title(ax,sprintf('%c  Global peak, {\\it m} = %d',char('a'+3*(mm-1)),m));
  if mm==1
   labels={'DLC 1.2, 12 m s^{-1}','DLC 2.4A, 14 m s^{-1}','DLC 6.4, 22 m s^{-1}'};
   for ir=1:3,plot(ax,NaN,NaN,'Color',colors(ir,:),'LineStyle','none','Marker',markers{ir},'MarkerFaceColor',colors(ir,:),'DisplayName',labels{ir});end
   lg=legend(ax,'NumColumns',3,'Box','off','FontSize',8);lg.Layout.Tile='north';
  end
 elseif panel==2
  xticks(ax,[1 2]);xticklabels(ax,{'12 to 24','24 to 48'});xlim(ax,[.75 2.25]);
  xlabel(ax,'Nested refinement');ylabel(ax,'Maximum member-field change (%)');
  yline(ax,1,'--','Color',[.45 .45 .45],'HandleVisibility','off');
  title(ax,sprintf('%c  Member field, {\\it m} = %d',char('b'+3*(mm-1)),m));
  if mm==1
   a=plot(ax,NaN,NaN,':o','Color',[.3 .3 .3],'MarkerFaceColor','w','MarkerSize',3,'DisplayName','Single interface');
   b=plot(ax,NaN,NaN,'-o','Color',[.3 .3 .3],'MarkerFaceColor',[.3 .3 .3],'MarkerSize',3,'DisplayName','Multiple stations');
   legend(ax,[a b],'Location','southwest','Box','off','FontSize',7.5);
  end
 else
  beta=(1./cos(pi./ns)).^m;
  plot(ax,ns,100*(beta-1),'k--','LineWidth',1.3,'Marker','d','MarkerSize',3,'DisplayName','Continuous upper bound');
  xlabel(ax,'Circumference points per end');ylabel(ax,'Peak ratio above sampled maximum (%)');xticks(ax,ns);xlim(ax,[10 50]);
  title(ax,sprintf('%c  Fine-grid ratio and bound, {\\it m} = %d',char('c'+3*(mm-1)),m));
  if mm==1,legend(ax,'Location','northeast','Box','off','FontSize',7.5);end
 end
 box(ax,'off');ax.YLim(1)=0;
end,end
savefig(fig,fullfile(out,'Fig_M3_circumferential_sampling.fig'));
print(fig,fullfile(out,'Fig_M3_circumferential_sampling.svg'),'-dsvg');
exportgraphics(fig,fullfile(out,'Fig_M3_circumferential_sampling.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(out,'Fig_M3_circumferential_sampling.png'),'Resolution',180);close(fig);
end
