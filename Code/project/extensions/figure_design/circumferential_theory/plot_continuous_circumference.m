function plot_continuous_circumference()
out=fileparts(mfilename('fullpath'));D=readtable(fullfile(out,'source_global_metrics.csv'),'Delimiter',',','VariableNamingRule','preserve','TextType','string');
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',8.5,'defaultAxesLineWidth',.65,'defaultLineLineWidth',1.25);
blue=[0 .447 .698];orange=[.835 .369 0];green=[0 .62 .451];gray=[.4 .4 .4];
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 18 15]);tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile(tl);hold(ax,'on');tt=linspace(0,2*pi,361);plot(ax,cos(tt),sin(tt),'-','Color',[.75 .75 .75]);
n=12;theta=(0:n-1)*2*pi/n;delta=pi/n;
plot(ax,cos(theta),sin(theta),'o','Color',blue,'MarkerFaceColor',blue,'MarkerSize',3);
plot(ax,[0 1],[0 0],'-','Color',blue);plot(ax,[0 cos(2*delta)],[0 sin(2*delta)],'-','Color',blue);
plot(ax,[0 cos(delta)],[0 sin(delta)],'-','Color',orange,'LineWidth',1.5);plot(ax,cos(delta),sin(delta),'d','Color',orange,'MarkerFaceColor','w','MarkerSize',6);
plot(ax,[0 -1],[0 0],':','Color',gray);
arc=linspace(0,2*delta,40);plot(ax,.45*cos(arc),.45*sin(arc),'-','Color',orange);
text(ax,.58,.17,'2\pi/n','FontSize',8.5,'Color',orange);text(ax,1.08,-.08,'\theta_i','FontSize',8.5);text(ax,.83,.58,'\theta_{i+1}','FontSize',8.5);text(ax,-1.25,-.05,'\theta_i+\pi','FontSize',8.5);
text(ax,0,-1.27,'\sigma(\theta,t) = a(t) + b(t) cos\theta + c(t) sin\theta','HorizontalAlignment','center','FontSize',8.5);
text(ax,0,-1.53,'Even, uniform antipodal grid; n \geq 4','HorizontalAlignment','center','FontSize',8.5);
title(ax,'a  First-harmonic member-end stress');axis(ax,'equal');axis(ax,'off');xlim(ax,[-1.55 1.55]);ylim(ax,[-1.65 1.2]);
ax=nexttile(tl);hold(ax,'on');phi=linspace(0,30,301)';yv=zeros(numel(phi),2);summary=[];
for j=1:2,m=[3 5];m=m(j);co=blue;if j==2,co=orange;end
 y=(abs(cosd(phi-15))/cosd(15)).^m;yv(:,j)=y;plot(ax,phi,y,'Color',co,'LineStyle',char("-"),'DisplayName',sprintf('m = %d',m));
 plot(ax,[0 30],[1 1],'o','Color',co,'MarkerFaceColor','w','HandleVisibility','off');plot(ax,15,sec(pi/12)^m,'d','Color',co,'MarkerFaceColor',co,'HandleVisibility','off');
 summary=[summary;12,m,sec(pi/12)^m,max(y)];
end
yline(ax,1,':','Color',gray,'HandleVisibility','off');xline(ax,15,':','Color',gray,'HandleVisibility','off');
xlabel(ax,'Circumference angle (deg)');ylabel(ax,'J(\theta) / J_{grid}');xticks(ax,[0 15 30]);xlim(ax,[0 30]);ylim(ax,[.99 1.22]);
title(ax,'b  Sharp half-grid bending construction');legend(ax,'Location','south','Box','off','FontSize',8.5);
text(ax,15,1.205,'J_{cont}/J_{grid} = sec(\pi/n)^m','HorizontalAlignment','center','FontSize',8.5);
ax=nexttile(tl);hold(ax,'on');ns=[12 24 48];plotrows=[];
for j=1:2,m=[3 5];m=m(j);co=blue;if j==2,co=orange;end
 actual=zeros(1,3);
 for k=1:3
  q=D(D.m==m&D.n_circumference==ns(k),:);v=zeros(height(q),1);
  for z=1:height(q),q48=D(D.m==m&D.record_id==q.record_id(z)&D.model==q.model(z)&D.n_circumference==48,:);assert(height(q48)==1);v(z)=q48.peak_rate/q.peak_rate(z)-1;end
  actual(k)=100*max(v);plotrows=[plotrows;ns(k),m,actual(k),100*(sec(pi/ns(k))^m-1)];
 end
 plot(ax,ns,actual,'-o','Color',co,'MarkerFaceColor',co,'MarkerSize',4,'DisplayName',sprintf('Observed 48/n, m = %d',m));
 plot(ax,ns,100*((1./cos(pi./ns)).^m-1),'--d','Color',co,'MarkerSize',4,'DisplayName',sprintf('Continuous bound, m = %d',m));
end
xlabel(ax,'Circumference samples per end, n');ylabel(ax,'Peak margin above sampled maximum (%)');xticks(ax,ns);xlim(ax,[10 50]);ylim(ax,[0 20]);title(ax,'c  Actual refinement and analytic envelope');legend(ax,'Location','northeast','Box','off','FontSize',8);
ax=nexttile(tl);hold(ax,'on');ncurve=(4:2:80)';control=zeros(numel(ncurve),2);
for j=1:2,m=[3 5];m=m(j);co=blue;if j==2,co=orange;end
 control(:,j)=100*(1-.95*cos(pi./ncurve).^m);
 plot(ax,ncurve,control(:,j),'-','Color',co,'DisplayName',sprintf('m = %d',m));
 plot(ax,ns,100*(1-.95*cos(pi./ns).^m),'s','Color',co,'MarkerFaceColor','w','HandleVisibility','off');
end
yline(ax,5,':','Color',gray,'HandleVisibility','off');text(ax,13,5.8,'5% discrete criterion','Color',gray,'FontSize',8.5);
xlabel(ax,'Circumference samples per end, n');ylabel(ax,'Continuous location-deficit upper bound (%)');xlim(ax,[10 50]);ylim(ax,[4 22]);xticks(ax,ns);title(ax,'d  Composition with a discrete certificate');legend(ax,'Location','northeast','Box','off','FontSize',8.5);
text(ax,28,12,'C_{cont} \leq 1 - (1-c)/\beta_{n,m}','HorizontalAlignment','center','FontSize',8.5);
for ax=findall(f,'Type','axes')',box(ax,'off');ax.XAxis.Exponent=0;ax.YAxis.Exponent=0;end
set(findall(f,'-property','FontName'),'FontName','Times New Roman');
texts=findall(f,'Type','text');
for j=1:numel(texts)
 s=string(texts(j).String);if isempty(s),continue;end
 s=replace(s,["\theta","\sigma","\pi","\geq","\leq","\beta"],["theta","sigma","pi",">=","<=","beta"]);
 s=replace(s,'sigma(theta,t) = a(t) + b(t) cos theta + c(t) sin theta','Axial history + two bending histories');
 s=replace(s,'sigma(theta,t) = a(t) + b(t) costheta + c(t) sintheta','Axial history + two bending histories');
 s=replace(s,'theta_i+pi','Opposite sample');s=replace(s,'theta_{i+1}','Next sample');s=replace(s,'theta_i','Sample i');
 s=replace(s,'2pi/n','2 pi / n');
 s=regexprep(s,'(?<![A-Za-z0-9_])m(?= *=)','{\\it m}');
 texts(j).String=cellstr(s);texts(j).Interpreter='tex';
end
writetable(table(phi,yv(:,1),yv(:,2),'VariableNames',{'theta_deg','normalized_J_m3','normalized_J_m5'}),fullfile(out,'sharp_construction_curve.csv'));
writetable(array2table(summary,'VariableNames',{'n','m','analytic_beta','computed_curve_maximum'}),fullfile(out,'sharp_equality.csv'));
writetable(array2table(plotrows,'VariableNames',{'n','m','max_observed_48_to_n_margin_pct','analytic_continuous_margin_pct'}),fullfile(out,'actual_and_analytic_margins.csv'));
writetable(table(ncurve,control(:,1),control(:,2),'VariableNames',{'n','continuous_deficit_bound_m3_pct','continuous_deficit_bound_m5_pct'}),fullfile(out,'control_deficit_conversion.csv'));
assert(max(abs(summary(:,3)-summary(:,4)))<2e-14);
assert(all(plotrows(:,3)<=plotrows(:,4)+1e-12));
id='Fig_C1_continuous_circumference';f.PaperUnits='centimeters';f.PaperSize=f.Position(3:4);f.PaperPosition=[0 0 f.Position(3:4)];f.PaperPositionMode='manual';f.Renderer='painters';
savefig(f,fullfile(out,id+".fig"));print(f,fullfile(out,id+".svg"),'-dsvg');print(f,fullfile(out,id+".pdf"),'-dpdf','-painters');print(f,fullfile(out,id+".png"),'-dpng','-r300');
svg=fileread(fullfile(out,id+".svg"));svg=regexprep(svg,'width="([0-9.]+)" height="([0-9.]+)"','width="180mm" height="150mm" viewBox="0 0 $1 $2"','once');
fp=fopen(fullfile(out,id+".svg"),'w','n','UTF-8');fprintf(fp,'%s',svg);fclose(fp);
assert(isempty(regexp(svg,'<image[ >]','once')));assert(numel(regexp(svg,'<text[ >]'))>20);close(f);
v=struct('status','PASS_ANALYTIC_EQUALITY_AND_SAVED_REFINEMENT','actual_matlab_version',version,'source_record_count',3,'source_recovery_operators',2,'formal_domain_unchanged',true,'dense_curve_is_analytic',true,'actual_refinement_is_finite_48_point_comparison',true,'sharpness_max_abs_difference',max(abs(summary(:,3)-summary(:,4))));
disp(v);
end
