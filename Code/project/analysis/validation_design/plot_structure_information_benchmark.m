function plot_structure_information_benchmark()
here=fileparts(mfilename('fullpath')); data=fullfile(here,'benchmark');out=fullfile(here,'figures');
if ~exist(out,'dir'),mkdir(out);end
blue=[0 114 178]/255;orange=[213 94 0]/255;green=[0 158 115]/255;gray=[102 102 102]/255;
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.65, ...
 'defaultLineLineWidth',1.3,'defaultAxesBox','off','defaultFigureColor','w');
S=readtable(fullfile(data,'same_packet_signals.csv'));
P=readtable(fullfile(data,'same_packet_pair.csv'));
single=readtable(fullfile(data,'single_residual_phase.csv'));
rot=readtable(fullfile(data,'residual_rotation.csv'));
comp=readtable(fullfile(data,'spatial_competition.csv'));
f=figure('Visible','off','Units','centimeters','Position',[2 2 18 6.8]);
tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
ax=nexttile;sel=S.time_s<=2;
plot(ax,S.time_s(sel),S.retained_a(sel),'Color',blue);hold(ax,'on');
plot(ax,S.time_s(sel),S.residual_B(sel),'--','Color',orange);
xlabel(ax,'Time (s)');ylabel(ax,'Stress contribution (MPa)');ylim(ax,[-1.2 1.2]);xticks(ax,0:1:2);
legend(ax,{'a = zA','zB = -a'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'a','Same transmitted information');
ax=nexttile;j=P(P.m==3,:);Y=[j.A_J_plus j.B_J_plus;j.A_J_minus j.B_J_minus]/j.expected_peak_J;
hold(ax,'on');barhandles=gobjects(1,2);colors=[blue;orange];
for z=1:2
 for k=1:2
  xc=k+(z-1.5)*.32;w=.28;
  h=patch(ax,xc+[-w/2 w/2 w/2 -w/2],[0 0 Y(k,z) Y(k,z)],colors(z,:),'EdgeColor','none');
  if k==1,barhandles(z)=h;end
 end
end
ax.XLim=[.5 2.5];
ylim(ax,[0 1.16]);yticks(ax,[0 .5 1]);xticks(ax,[1 2]);xticklabels(ax,{'Plus side','Minus side'});
ylabel(ax,'Normalized fatigue rate');legend(ax,barhandles,{'Input A','Input B'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'b','Peak-location reversal');
ax=nexttile;v=[P.worst_control_deficit(1),P.minimax_field_error(1)];
hold(ax,'on');colors=[orange;green];
for z=1:2,patch(ax,z+[-.275 .275 .275 -.275],[0 0 v(z) v(z)],colors(z,:),'EdgeColor','none');end
ax.XLim=[.5 2.5];
xticks(ax,[1 2]);xticklabels(ax,{'Location','Field'});ylim(ax,[0 1.16]);yticks(ax,[0 .5 1]);
ylabel(ax,'Best attainable worst-case error');
for z=1:2,text(ax,z,v(z)+.045,sprintf('%.1f',v(z)),'HorizontalAlignment','center','FontSize',9);end
text(ax,1.5,-.29,'Same visible packet; either exponent','HorizontalAlignment','center','FontSize',8,'Clipping','off');
panel(ax,'c','Decision lower bounds');
set(findall(f,'-property','Interpreter'),'Interpreter','none');
set(findall(f,'-property','TickLabelInterpreter'),'TickLabelInterpreter','none');
exportall(f,out,'benchmark_B01_same_packet');close(f);
f=figure('Visible','off','Units','centimeters','Position',[2 2 18 12.8]);
tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
ax=nexttile;sel=single.m==3 & single.amplitude==.05;q=single(sel,:);x=q.phase_rad*180/pi;
plot(ax,x,q.field_error,'-o','Color',blue,'MarkerIndices',1:3:numel(x),'MarkerSize',3.5);hold(ax,'on');
plot(ax,x,q.field_certificate,'--','Color',green);yline(ax,.05,':','Color',gray,'LineWidth',1);
xlim(ax,[0 180]);xticks(ax,[0 45 90 135 180]);ylim(ax,[0 .19]);
xlabel(ax,'Residual phase (deg)');ylabel(ax,'Peak-normalized field error');
legend(ax,{'Actual','Axis = oracle bound','5% target'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'a','Synchronization: one residual');
ax=nexttile;sel=rot.m==3 & rot.amplitude==.5 & abs(rot.phase_rad-pi)<1e-10;q=rot(sel,:);x=q.rotation_rad*180/pi;
plot(ax,x,q.field_certificate,'-o','Color',blue,'MarkerIndices',1:2:numel(x),'MarkerSize',3.5);hold(ax,'on');
plot(ax,x,q.oracle_field_certificate,'--','Color',green);
plot(ax,x,q.field_error,':','Color',orange);
xlim(ax,[0 90]);xticks(ax,[0 22.5 45 67.5 90]);ylim(ax,[0 8.5]);
xlabel(ax,'Residual-coordinate rotation (deg)');ylabel(ax,'Peak-normalized field error');
legend(ax,{'Axis bound','Oracle bound','Actual'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'b','Coordinate-dependent bounds');
ax=nexttile;hold(ax,'on');colors=[blue;orange;green];marks={'o','s','^'};
for k=1:3
 amps=[.1 .5 1];q=rot(rot.m==3 & rot.amplitude==amps(k) & abs(rot.phase_rad-pi)<1e-10,:);
 plot(ax,q.rotation_rad*180/pi,q.triangle_excess_relative_peak_root,['-' marks{k}],'Color',colors(k,:), ...
  'MarkerIndices',1:2:height(q),'MarkerSize',3.5);
end
xlim(ax,[0 90]);xticks(ax,[0 22.5 45 67.5 90]);ylim(ax,[0 .5]);
xlabel(ax,'Residual-coordinate rotation (deg)');ylabel(ax,'Excess residual root / peak full root');
legend(ax,{'b = 0.1','b = 0.5','b = 1.0'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'c','Multidimensional cancellation');
ax=nexttile;sel=comp.m==3 & comp.amplitude==.03 & abs(comp.phase_rad-pi)<1e-10;q=comp(sel,:);
plot(ax,q.retained_bending_gain,q.field_certificate,'-o','Color',blue,'MarkerSize',3.5);hold(ax,'on');
plot(ax,q.retained_bending_gain,q.control_certificate,'--s','Color',orange,'MarkerSize',3.5);
yline(ax,.05,':','Color',gray,'LineWidth',1);xlim(ax,[0 .1]);xticks(ax,[0 .025 .05 .075 .1]);ylim(ax,[0 .19]);
xlabel(ax,'Retained axial-bending coupling, g');ylabel(ax,'Certified relative error');
legend(ax,{'Field','Point choice','5% target'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8);
panel(ax,'d','Competing locations');
exportall(f,out,'benchmark_B02_mechanism_decomposition');close(f);
end
function panel(ax,label,txt)
title(ax,[label '  ' txt],'FontSize',10,'FontWeight','bold','FontName','Times New Roman','HorizontalAlignment','left');
ax.TitleHorizontalAlignment='left';ax.TickDir='out';ax.Layer='top';
end
function exportall(f,out,name)
f.Renderer='painters';
f.PaperUnits='centimeters';f.PaperSize=f.Position(3:4);f.PaperPosition=[0 0 f.Position(3:4)];f.PaperPositionMode='manual';
savefig(f,fullfile(out,[name '.fig']));
print(f,fullfile(out,[name '.pdf']),'-dpdf','-painters');
print(f,fullfile(out,[name '.png']),'-dpng','-r300');
print(f,fullfile(out,[name '.svg']),'-dsvg');
svg=fileread(fullfile(out,[name '.svg']));
viewport=sprintf('width="%gmm" height="%gmm" viewBox="0 0 $1 $2"',f.Position(3)*10,f.Position(4)*10);
svg=regexprep(svg,'width="([0-9.]+)" height="([0-9.]+)"',viewport,'once');
fid=fopen(fullfile(out,[name '.svg']),'w','n','UTF-8');fprintf(fid,'%s',svg);fclose(fid);
end
