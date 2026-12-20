function plot_mechanics()
out=fileparts(mfilename('fullpath')); maxNumCompThreads(1);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',9,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.25);
options=detectImportOptions(fullfile(out,'nine_station_family_summary.csv'));options=setvartype(options,{'family','component'},'string');D=readtable(fullfile(out,'nine_station_family_summary.csv'),options);
families=["1.2","2.4A","2.4B","2.4C","6.4"];
colors=[0 .447 .698;.902 .624 0;0 .620 .451;.800 .475 .655;.835 .369 0];
markers={'o','s','^','d','v'};
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 15.5]);
tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for panel=1:4
 ax=nexttile(tl);hold(ax,'on'); component=["Mx","My","Mx","My"]; c=component(panel);
 for k=1:numel(families)
  s=D(D.family==families(k) & D.component==c,:);s=sortrows(s,'height_m');
  if panel<=2,yy=100*s.centered_normalized_RMS_error_median;else,yy=1+s.J3_relative_error_median;end
  plot(ax,s.height_m,yy,'Color',colors(k,:),'Marker',markers{k},'MarkerSize',3.8,'DisplayName',"DLC "+families(k));
 end
 xlim(ax,[0 87.5]);xticks(ax,[0 23 46 69 87.5]);xlabel(ax,'Station height (m)');
 if panel<=2,ylabel(ax,'Normalized RMS difference (%)');ylim(ax,[0 40]);else,ylabel(ax,'Range-power rate ratio (transport / direct)');ylim(ax,[.3 1.1]);yline(ax,1,':','Color',[.4 .4 .4],'HandleVisibility','off');end
 if panel<=2,title(ax,sprintf('%c  {\\it M}_%s',char(96+panel),extractAfter(c,1)),'FontWeight','bold');else,title(ax,sprintf('%c  {\\it M}_%s, {\\it m} = 3',char(96+panel),extractAfter(c,1)),'FontWeight','bold');end
 box(ax,'off');grid(ax,'off');
 if panel==1,lg=legend(ax,'NumColumns',5,'Box','off','FontSize',8);lg.Layout.Tile='north';end
end
export(fig,out,'Fig_M1_nine_station_transport');close(fig);
R=readtable(fullfile(out,'multistation_probe_metrics.csv'),'TextType','string');
ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"]; names={'1.2 / 12','2.4A / 14','6.4 / 22'};
methods=["single_interface","quarter","three_quarter"];
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 14]);tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for panel=1:4
 ax=nexttile(tl); hold(ax,'on'); m=3+2*mod(panel-1,2);
 if panel<=2
  values=zeros(3,3);
  for k=1:3,for j=1:3,r=R(R.record_id==ids(k) & R.m==m & R.recovery==methods(j),:);values(k,j)=100*r.relative_Linf_field_change;end,end
  b=bar(ax,values,'grouped');for j=1:3,b(j).FaceColor=colors(j,:);b(j).EdgeColor='none';end
  ylabel(ax,'Field change relative to midpoint (%)');title(ax,sprintf('%c  Field change, {\\it m} = %d',char(96+panel),m),'FontWeight','bold');
  if panel==1,lg=legend(ax,{'Single interface','Quarter segment','Three-quarter segment'},'NumColumns',3,'Box','off','FontSize',8);lg.Layout.Tile='north';end
 elseif panel==3
  values=zeros(3,2);
  for k=1:3,for j=1:2,r=R(R.record_id==ids(k) & R.recovery==methods(j+1),:);values(k,j)=100*max(r.relative_Linf_field_change);end,end
  b=bar(ax,values,'grouped');for j=1:2,b(j).FaceColor=colors(j+1,:);b(j).EdgeColor='none';end
  ylabel(ax,'Largest field change over {\it m} = 3, 5 (%)');title(ax,'c  Distribution sensitivity','FontWeight','bold');
 else
  values=zeros(3,2);
  for k=1:3,for j=1:2,r=R(R.record_id==ids(k) & R.m==1+2*j & R.recovery=="single_interface",:);values(k,j)=100*r.control_deficit_in_midpoint_field;end,end
  b=bar(ax,values,'grouped'); exponentColors=[.35 .35 .35;.65 .35 .65];for j=1:2,b(j).FaceColor=exponentColors(j,:);b(j).EdgeColor='none';end
  ylabel(ax,'Single-interface location deficit (%)');title(ax,'d  Location decision','FontWeight','bold');legend(ax,{'{\it m} = 3','{\it m} = 5'},'Location','northeast','Box','off');
 end
 xticks(ax,1:3);xticklabels(ax,names);xlabel(ax,'DLC / wind speed (m s^{-1})');box(ax,'off');
end
export(fig,out,'Fig_M2_recovery_information_and_distribution');close(fig);
report=cell(3,1);
for k=1:3
 tags=["quarter","midpoint","three_quarter"];tag=tags(k); s=load(fullfile(out,"multistation_operator_"+tag+".mat"),'loads','cut','H');
 [i,j,v]=find(s.loads);writetable(table(i,j,v,'VariableNames',{'DOF','Input','Value'}),fullfile(out,"equivalent_load_triplets_"+tag+".csv"));
 writematrix(s.cut,fullfile(out,"multistation_cut_"+tag+".csv"));
 report{k}=struct('variant',tag,'highest_station_columns_Frobenius_ratio',norm(s.H(:,49:54),'fro')/norm(s.H,'fro'), ...
  'rank_first_48_columns',rank(s.H(:,1:48)),'rank_all_54_columns',rank(s.H));
end
writejson(fullfile(out,'multistation_input_redundancy_check.json'),[report{:}]);
writejson(fullfile(out,'mechanics_figure_export.json'),struct('status','EXPORTED','actual_matlab',version, ...
 'figures',{{'Fig_M1_nine_station_transport','Fig_M2_recovery_information_and_distribution'}}, ...
 'formats',{{'fig','svg','pdf','png'}},'quantitative_source','MATLAB-computed CSV metrics','png_role','preview only'));
end
function export(fig,out,name)
savefig(fig,fullfile(out,name+".fig"));print(fig,fullfile(out,name+".svg"),'-dsvg');
exportgraphics(fig,fullfile(out,name+".pdf"),'ContentType','vector');exportgraphics(fig,fullfile(out,name+".png"),'Resolution',180);
end
function writejson(path,s),fid=fopen(path,'w','n','UTF-8');assert(fid>=0);fprintf(fid,'%s',jsonencode(s,'PrettyPrint',true));fclose(fid);end
