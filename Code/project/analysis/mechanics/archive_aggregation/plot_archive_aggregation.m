function plot_archive_aggregation()
out=fileparts(mfilename('fullpath'));
assert(isfile(fullfile(out,'aggregation_run_summary.json')),'Aggregation has not executed.');
run=jsondecode(fileread(fullfile(out,'aggregation_run_summary.json')));assert(run.records==342 && run.truth_files==684);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',8.5,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.2);
families=["1.2","2.4A","2.4B","2.4C","3.1","4.1","6.4"];
colors=[0 .447 .698;.902 .624 0];familyColors=[0 .447 .698;.902 .624 0;0 .62 .451;.8 .475 .655;.4 .4 .4;.337 .706 .914;.835 .369 0];
D=readtext(fullfile(out,'all_record_recovery_metrics.csv'),{'record_id','dlc'});
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 14]);tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
for panel=1:4
 ax=nexttile(tl);hold(ax,'on');
 if panel<=2
  for mm=1:2
   center=zeros(7,1);lo=center;hi=center;
   for k=1:7
    use=D.dlc==families(k)&D.m==1+2*mm;
    if panel==1,v=100*D.single_vs_multi_field_Linf(use);else,v=D.single_to_multi_peak_ratio(use);end
    center(k)=median(v);lo(k)=center(k)-pct(v,.25);hi(k)=pct(v,.75)-center(k);
   end
   errorbar(ax,(1:7)+(mm-1.5)*.18,center,lo,hi,'o','Color',colors(mm,:),'MarkerFaceColor',colors(mm,:), ...
    'MarkerSize',3.5,'LineStyle','none','CapSize',4,'DisplayName',sprintf('{\\it m} = %d',1+2*mm));
  end
  xticks(ax,1:7);xticklabels(ax,families);xlim(ax,[.5 7.5]);xlabel(ax,'DLC');
  if panel==1,ylabel(ax,'Single-to-multi field difference (%)');title(ax,'a  Record-wise spatial field');
   lg=legend(ax,'NumColumns',2,'Box','off');lg.Layout.Tile='north';
  else,ylabel(ax,'Single / multi peak');title(ax,'b  Record-wise peak magnitude');yline(ax,1,':','HandleVisibility','off');end
 elseif panel==3
  values=zeros(7,2);equivalent=values;
  for k=1:7,for mm=1:2,use=D.dlc==families(k)&D.m==1+2*mm;values(k,mm)=100*mean(D.same_control_member(use));equivalent(k,mm)=100*mean(D.single_member_within_1e_minus10_of_multi_peak(use));end,end
  b=bar(ax,values,'grouped');for mm=1:2,b(mm).FaceColor=colors(mm,:);b(mm).EdgeColor='none';end
  drawnow;for mm=1:2,plot(ax,b(mm).XEndPoints,equivalent(:,mm),'d','LineStyle','none','Color',colors(mm,:),'MarkerFaceColor','w','MarkerSize',4,'HandleVisibility','off');end
  xticks(ax,1:7);xticklabels(ax,families);ylim(ax,[0 104]);xlabel(ax,'DLC');ylabel(ax,'Member agreement / equivalence (%)');title(ax,'c  Spatial selection and equivalence');
 else
  for mm=1:2
   use=D.m==1+2*mm;scatter(ax,100*D.single_vs_multi_field_Linf(use),100*D.single_control_deficit_in_multi_field(use),12, ...
    colors(mm,:),'filled','MarkerFaceAlpha',.4,'MarkerEdgeAlpha',.4);
  end
  xlabel(ax,'Field difference (%)');ylabel(ax,'Single-selected point deficit (%)');title(ax,'d  Field change and decision consequence');
 end
 box(ax,'off');
end
export(fig,out,'Fig_A1_archive_recovery_comparison');close(fig);
G=readtext(fullfile(out,'condition_contributions.csv'),{'model','target_definition','group_type','group_label','dlc'});
C=readtext(fullfile(out,'record_contributions.csv'),{'record_id','dlc','model'});
base=G.model=="multilevel54" & G.target_definition=="common_multilevel_aggregate_controller";
speeds=unique(G.wind_speed_label(isfinite(G.wind_speed_label)))';heat=zeros(7,numel(speeds),2)+NaN;stack=zeros(3,7);
for k=1:7
 s=G(base & G.group_type=="DLC" & G.dlc==families(k),:);s=sortrows(s,'m');
 stack(:,k)=100*[s.exposure_fraction(1);s.range_moment_fraction];
 for mm=1:2,for j=1:numel(speeds)
  s=G(base & G.group_type=="DLC_speed" & G.dlc==families(k) & G.m==1+2*mm & G.wind_speed_label==speeds(j),:);
  if ~isempty(s),heat(k,j,mm)=100*s.range_moment_fraction;end
 end,end
end
positiveHeat=heat(isfinite(heat));assert(all(positiveHeat>0));
logLimits=[floor(log10(min(positiveHeat))) ceil(log10(max(positiveHeat)))];
heatColors=parula(256);colorbarHandles=gobjects(2,1);
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 15]);tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);b=bar(ax,stack,'stacked');for k=1:7,b(k).FaceColor=familyColors(k,:);b(k).EdgeColor='none';end
xticklabels(ax,{'Exposure','{\it m} = 3','{\it m} = 5'});ylabel(ax,'Share (%)');ylim(ax,[0 100]);title(ax,'a  Exposure and range-power contributions');box(ax,'off');
lg=legend(ax,families,'NumColumns',7,'Box','off','FontSize',8);lg.Layout.Tile='north';
for mm=1:2
 ax=nexttile(tl);hold(ax,'on');
 for k=1:7,for j=1:numel(speeds)
  value=heat(k,j,mm);if ~isfinite(value),continue,end
  colorIndex=1+round(255*(log10(value)-logLimits(1))/diff(logLimits));colorIndex=max(1,min(256,colorIndex));
  patch(ax,j+[-.49 .49 .49 -.49],k+[-.49 -.49 .49 .49],heatColors(colorIndex,:),'EdgeColor','none');
 end,end
 ax.Color='w';ax.YDir='reverse';xlim(ax,[.5 numel(speeds)+.5]);ylim(ax,[.5 7.5]);
 colormap(ax,heatColors);clim(ax,logLimits);colorbarHandles(mm)=colorbar(ax);
 xticks(ax,1:numel(speeds));xticklabels(ax,string(speeds));yticks(ax,1:7);yticklabels(ax,families);
 xlabel(ax,'Wind-speed label (m s^{-1})');ylabel(ax,'DLC');title(ax,sprintf('%c  Contributions (%%) at {\\it m} = %d controller',char('a'+mm),1+2*mm));
end
ax=nexttile(tl);hold(ax,'on');for mm=1:2,s=C(C.model=="multilevel54" & C.m==1+2*mm,:);v=sort(s.weighted_contribution_fraction,'descend');semilogx(ax,1:numel(v),100*cumsum(v),'Color',colors(mm,:),'DisplayName',sprintf('{\\it m} = %d',1+2*mm));end
ax.XScale='log';xticks(ax,[1 5 20 100 342]);xlim(ax,[1 342]);ylim(ax,[0 100]);xlabel(ax,'Number of highest-contributing records');ylabel(ax,'Cumulative contribution (%)');title(ax,'d  Concentration across source trajectories');legend(ax,'Location','southeast','Box','off');box(ax,'off');
drawnow;
for mm=1:2
 cb=colorbarHandles(mm);position=cb.Position;cb.Visible='off';
 ca=axes(fig,'Units',cb.Units,'Position',position,'YAxisLocation','right','XTick',[], ...
  'YLim',logLimits,'XLim',[0 1],'Box','on','LineWidth',.65);hold(ca,'on');
 boundaries=linspace(logLimits(1),logLimits(2),257);
 for j=1:256,patch(ca,[0 1 1 0],boundaries([j j j+1 j+1]),heatColors(j,:),'EdgeColor','none');end
 ticks=2*ceil(logLimits(1)/2):2:logLimits(2);yticks(ca,ticks);
 yticklabels(ca,arrayfun(@(x)sprintf('10^{%d}',x),ticks,'UniformOutput',false));
 ca.Layer='top';
end
export(fig,out,'Fig_A2_manufacturer_weighted_contributions');close(fig);
F=readtext(fullfile(out,'member_aggregate_fields.csv'),{'model','weighting_scenario'});
W=readtext(fullfile(out,'occurrence_count_only_comparison.csv'),{'model'});
P=readtext(fullfile(out,'aggregate_control_points.csv'),{'model','weighting_scenario'});
fig=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18.2 14]);tl=tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
modelNames=["single6","multilevel54"];methodColors=[.4 .4 .4;0 .447 .698];
for mm=1:2
 ax=nexttile(tl);hold(ax,'on');reference=F(F.model=="multilevel54" & F.m==1+2*mm & F.weighting_scenario=="manufacturer_relative_exposure",:);den=max(reference.maximum_member_rate);
 for im=1:2
  s=F(F.model==modelNames(im) & F.m==1+2*mm & F.weighting_scenario=="manufacturer_relative_exposure",:);s=sortrows(s,'member');
  semilogy(ax,s.member,s.maximum_member_rate/den,'Color',methodColors(im,:),'DisplayName',modelNames(im));
 end
 ax.YScale='log';xlabel(ax,'Physical member ID');ylabel(ax,'Member maximum / multistation peak');xlim(ax,[1 224]);title(ax,sprintf('%c  Aggregate spatial field, {\\it m} = %d',char('a'+mm-1),1+2*mm));box(ax,'off');
 if mm==1,lg=legend(ax,{'Single interface','Multiple stations'},'NumColumns',2,'Box','off');lg.Layout.Tile='north';end
end
ax=nexttile(tl);values=zeros(2,2);for im=1:2,for mm=1:2,s=W(W.model==modelNames(im) & W.m==1+2*mm,:);values(im,mm)=100*s.unit_count_vs_manufacturer_field_Linf;end,end
b=bar(ax,values,'grouped');for mm=1:2,b(mm).FaceColor=colors(mm,:);b(mm).EdgeColor='none';end
xticklabels(ax,{'Single interface','Multiple stations'});ylabel(ax,'Unit-count versus supplied-count field (%)');title(ax,'c  Occurrence-count effect at fixed durations');legend(ax,{'{\it m} = 3','{\it m} = 5'},'Box','off');box(ax,'off');
ax=nexttile(tl);hold(ax,'on');row=0;rowlabels=cell(4,1);
for im=1:2,for mm=1:2
 row=row+1;readableNames=["Single","Multiple"];rowlabels{row}=sprintf('%s, {\\it m} = %d',readableNames(im),1+2*mm);
 a=P(P.model==modelNames(im)&P.m==1+2*mm&P.weighting_scenario=="manufacturer_relative_exposure",:);
 scenarioNames=["manufacturer_relative_exposure","unit_occurrence_counts","equal_record_rate"];
 for scenario=1:3
  s=P(P.model==modelNames(im)&P.m==1+2*mm&P.weighting_scenario==scenarioNames(scenario),:);
  if a.controlling_member==s.controlling_member,color=[.94 .95 .96];else,color=[1 .93 .76];end
  rectangle(ax,'Position',[scenario-.48,row-.47,.96,.94],'FaceColor',color,'EdgeColor','w');
  text(ax,scenario,row,sprintf('M%d\nP%d',s.controlling_member,s.controlling_point),'HorizontalAlignment','center','FontSize',8);
 end
end,end
xlim(ax,[.5 3.5]);ylim(ax,[.5 4.5]);ax.YDir='reverse';xticks(ax,1:3);xticklabels(ax,{'Given counts','Unit counts','Equal rates'});yticks(ax,1:4);yticklabels(ax,rowlabels);title(ax,'d  Aggregate controlling member / point');box(ax,'off');
export(fig,out,'Fig_A3_aggregate_fields_and_weighting');close(fig);
end
function T=readtext(path,names),options=detectImportOptions(path);options=setvartype(options,names,'string');T=readtable(path,options);end
function y=pct(v,p),v=sort(v);x=1+(numel(v)-1)*p;a=floor(x);b=ceil(x);y=v(a)+(x-a)*(v(b)-v(a));end
function export(fig,out,name),savefig(fig,fullfile(out,name+".fig"));print(fig,fullfile(out,name+".svg"),'-dsvg');exportgraphics(fig,fullfile(out,name+".pdf"),'ContentType','vector');exportgraphics(fig,fullfile(out,name+".png"),'Resolution',180);end
