function report=plot_actual_packet_bridge
here=fileparts(mfilename('fullpath'));stage=fileparts(here);
addpath(fullfile(stage,'figures_formal'));
src=fullfile(stage,'certificate','results','p2_actual_packet_bridge');out=fullfile(here,'figures');
if ~isfolder(out),mkdir(out);end
diary(fullfile(out,'benchmark_B03_actual_packet_bridge_plot.log'));cleanup=onCleanup(@()diary('off'));
fprintf('B03 interface bridge | %s | %s\n',version,datestr(now,30));
S=jsondecode(fileread(fullfile(src,'summary.json')));assert(S.samples==513 && S.duration_s==8 && isequal(S.exponents(:)',[3 5]));
assert(S.original_numeric_packet_equal&&S.axis_packet_equal&&S.scientific_decoder_outputs_equal);
assert(S.joint_has_no_gain&&S.anchor_prediction_kept_unchanged&&S.whole_schema_files_equal);
E=load(fullfile(src,'diagnostic_evidence.mat'));
assert(isequaln(E.pPlus,E.pMinus)&&isequaln(E.oPlus.predJ,E.oMinus.predJ));
assert(isequaln(E.JPlus,flipud(E.JMinus)));
A=readledger(fullfile(src,'original_packet_fields.csv'));
W=readledger(fullfile(src,'axis_packet_fields.csv'));
O=readledger(fullfile(src,'scientific_output_fields.csv'));
assert(all(A.equal)&&all(W.equal)&&all(O.equal));
assert(strcmp(ff_hash(fullfile(src,'plus_axis_packet.mat')),ff_hash(fullfile(src,'minus_axis_packet.mat'))));
col=[.4 .4 .4;0 158 115;0 114 178]/255;col(1,:)=[.4 .4 .4];
blue=[0 114 178]/255;orange=[213 94 0]/255;gray=[.4 .4 .4];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
 'defaultAxesFontSize',9,'defaultTextFontSize',9,'defaultAxesLineWidth',.65, ...
 'defaultLineLineWidth',1.25,'defaultAxesBox','off','defaultFigureColor','w');
rows={};dec={};widths={};rs=0;ds=0;ws=0;
inputs=["Plus","Minus"];recipes=["Axis","Joint8","Two fixed anchors"];
for v=1:2
 if v==1,truth=E.JPlus;pred=E.oPlus.predJ;base=E.oPlus.axis;anch=E.ePlus.axis;
 else,truth=E.JMinus;pred=E.oMinus.predJ;base=E.oMinus.axis;anch=E.eMinus.axis;end
 for r=1:3
  if r<=2,box=base;else,box=anch;end
  for z=1:2
   peak=max(truth(:,z));ws=ws+1;
   widths{ws}=struct('input',inputs(v),'recipe',recipes(r),'m',S.exponents(z), ...
    'max_normalized_width',max(box.upper(:,z)-box.lower(:,z))/peak);
   ds=ds+1;selected=box.selected_index(z);
   dec{ds}=struct('input',inputs(v),'recipe',recipes(r),'m',S.exponents(z), ...
    'selected_index',selected,'actual_control_deficit',1-truth(selected,z)/peak, ...
    'control_bound',box.control_bound(z),'actual_field_error',max(abs(pred(:,z)-truth(:,z)))/peak, ...
    'field_bound',box.field_bound(z),'accepted',box.accepted(z));
   for p=1:2
    rs=rs+1;rows{rs}=struct('input',inputs(v),'site',p,'recipe',recipes(r),'m',S.exponents(z), ...
     'truth',truth(p,z),'prediction',pred(p,z),'lower',box.lower(p,z),'upper',box.upper(p,z), ...
     'peak',peak,'normalized_truth',truth(p,z)/peak,'normalized_prediction',pred(p,z)/peak, ...
     'normalized_lower',box.lower(p,z)/peak,'normalized_upper',box.upper(p,z)/peak);
   end
  end
 end
end
R=struct2table([rows{:}]);D=struct2table([dec{:}]);I=struct2table([widths{:}]);
assert(all(D.selected_index==1)&&all(~D.accepted));
assert(max(D.actual_field_error(D.m==3))==.875);
F=vertcat(addstage(A,"Encoder"),addstage(W,"Axis wire"),addstage(O,"Scientific decoder"));
f=figure('Visible','off','Units','centimeters','Position',[2 2 18 17.5]);
t=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');
ax=nexttile;axis(ax,[0 1 0 1]);axis(ax,'off');hold(ax,'on');
panel(ax,'a','Actual frozen interface');
boxtext(ax,[.01 .66 .25 .24],{'Input +'},blue);
boxtext(ax,[.01 .26 .25 .24],{'Input -'},orange);
arrowline(ax,[.27 .44],[.78 .77],gray);arrowline(ax,[.27 .44],[.38 .56],gray);
boxtext(ax,[.44 .43 .53 .51],{'Frozen encoder / v6 write',sprintf('%d bytes per file',S.plus_file_bytes),'Original bytes identical'},gray);
arrowline(ax,[.71 .71],[.41 .34],gray);
boxtext(ax,[.44 .01 .53 .31],{'Read / common decoder','Shared public matrices'},blue);
text(ax,.01,.08,{'513 samples','per input'},'FontSize',8.5,'VerticalAlignment','middle');
ax=nexttile;hold(ax,'on');panel(ax,'b','Packet and output equality');
tables={A,W,O};labs={'Encoder packet','Axis wire packet','Scientific output'};
for r=1:3
 for j=1:height(tables{r}),plot(ax,j,4-r,'o','MarkerSize',5,'MarkerFaceColor',col(2,:),'MarkerEdgeColor',col(2,:));end
 text(ax,11.7,4-r,sprintf('%d / %d',sum(tables{r}.equal),height(tables{r})),'VerticalAlignment','middle');
end
ax.YTick=1:3;ax.YTickLabel=fliplr(labs);ax.XTick=[1 5 11];ax.YLim=[.4 3.6];ax.XLim=[.5 14];
xlabel(ax,'Top-level field index');
text(ax,.5,.72,'Includes nested numerical budgets','FontSize',8.5);
for z=1:2
 ax=nexttile;hold(ax,'on');panel(ax,char('b'+z),sprintf('Intervals and prediction, m = %d',S.exponents(z)));
 for r=1:3
  Q=R(R.m==S.exponents(z)&R.recipe==recipes(r),:);
  xx=(1:4)'+(r-2)*.18;
  for j=1:4
   plot(ax,[xx(j) xx(j)],[Q.normalized_lower(j) Q.normalized_upper(j)],'-','Color',col(r,:),'LineWidth',1.4);
   plot(ax,xx(j)+[-.055 .055],repmat(Q.normalized_lower(j),1,2),'-','Color',col(r,:));
   plot(ax,xx(j)+[-.055 .055],repmat(Q.normalized_upper(j),1,2),'-','Color',col(r,:));
  end
 end
 Q=R(R.m==S.exponents(z)&R.recipe==recipes(1),:);
 plot(ax,1:4,Q.normalized_truth,'kd','MarkerFaceColor','w','MarkerSize',5);
 plot(ax,1:4,Q.normalized_prediction,'kx','MarkerSize',6,'LineWidth',1.2);
 ax.XLim=[.5 4.5];ax.YLim=[-.06 1.11];ax.XTick=1:4;ax.XTickLabel={'Plus / 1','Plus / 2','Minus / 1','Minus / 2'};ax.XTickLabelRotation=18;
 ylabel(ax,'J / peak');
 if z==1
  h=gobjects(5,1);for r=1:3,h(r)=plot(ax,nan,nan,'-','Color',col(r,:));end
  h(4)=plot(ax,nan,nan,'kd','MarkerFaceColor','w');h(5)=plot(ax,nan,nan,'kx');
  legend(ax,h,{'Axis','Joint8','Two anchors','Truth','Prediction'},'Location','southoutside','NumColumns',3,'Box','off','FontSize',8.5);
 end
end
ax=nexttile;hold(ax,'on');panel(ax,'e','Selection retained, m = 3');
colors=[blue;orange];markers={'o','s'};
for v=1:2
 Q=D(D.m==3&D.input==inputs(v),:);
 plot(ax,(1:3)+(v-1.5)*.06,Q.control_bound,['-' markers{v}],'Color',colors(v,:),'MarkerFaceColor','w','MarkerSize',5);
 plot(ax,(1:3)+(v-1.5)*.06,Q.actual_control_deficit,':','Color',colors(v,:),'LineWidth',1.4);
end
ax.XLim=[.7 3.3];ax.YLim=[-.08 1.12];ax.XTick=1:3;ax.XTickLabel={'Axis','Joint8','Two anchors'};ylabel(ax,'Selected-point deficit');
legend(ax,{'Plus bound','Plus actual','Minus bound','Minus actual'},'Location','southoutside','NumColumns',2,'Box','off','FontSize',8.5);
ax=nexttile;hold(ax,'on');panel(ax,'f','Numerical interval widths');
for z=1:2
 yy=zeros(1,3);for r=1:3,yy(r)=max(I.max_normalized_width(I.m==S.exponents(z)&I.recipe==recipes(r)));end
 assert(all(yy>0));plot(ax,1:3,yy,['-' markers{z}],'Color',colors(z,:),'MarkerFaceColor','w','MarkerSize',5);
end
ax.YScale='log';ax.XLim=[.7 3.3];ax.XTick=1:3;ax.XTickLabel={'Axis','Joint8','Two anchors'};ylabel(ax,'Maximum interval width / peak');
legend(ax,{'Exponent 3','Exponent 5'},'Location','southoutside','Orientation','horizontal','Box','off','FontSize',8.5);
caption=['Two histories with identical axis packets and opposite controlling sites. ' ...
 'The pair is [a,a] and [a,-a], with a = -cos(2 pi t), the identity basis and response rows [1,1] and [1,-1], sampled over 8 s. ' ...
 '(a) Two prescribed two-channel inputs were encoded at rank 1, saved as original MAT-v6 files, reloaded and decoded with the same public matrices. Both files contain 6,560 bytes and their complete bytes match. ' ...
 '(b) All encoder fields, scientific decoder outputs and numerical budgets match. ' ...
 '(c,d) Pointwise intervals at the two sites for both inputs, normalized by their common true peak. Axis and joint8 intervals coincide because only one residual coordinate is discarded. Two fixed full-response root observations distinguish the inputs and contract their intervals, while the retained prediction is unchanged. ' ...
 '(e) The selected site remains site 1. Its actual deficit is zero for the plus input and one for the minus input; the anchor-refined bounds expose this distinction without changing that decision. ' ...
 '(f) Remaining interval widths include the recorded floating-point envelopes and are shown without clipping to zero. Every displayed variant fails the prescribed joint 5% field/control target for this pair. ' ...
 'The example uses two synthetic sites, 513 samples and a duration of 8 s.'];
finding=sprintf('The two original %d-byte files and all %d encoder fields are equal; scientific outputs agree, true fields exchange sites, and fixed anchors distinguish the intervals without changing the original prediction or selected site.',S.plus_file_bytes,height(A));
packet_files=["plus_axis_packet.mat";"minus_axis_packet.mat"];
packet_sha256=repmat(string(ff_hash(fullfile(src,'plus_axis_packet.mat'))),2,1);
packet_bytes=[S.plus_file_bytes;S.minus_file_bytes];samples=repmat(S.samples,2,1);duration_s=repmat(S.duration_s,2,1);
K=table(packet_files,packet_sha256,packet_bytes,samples,duration_s);
data=struct('intervals',R,'decisions',D,'interval_widths',I,'field_equality',F,'packets',K);
item=ff_export(f,out,"benchmark_B03_actual_packet_bridge",caption,finding,'Decision equivalence of two encoded load histories',data);
report=struct('status','EXECUTED_ACTUAL_PACKET_BRIDGE_FIGURE','schema','actual_packet_bridge','actual_matlab',version, ...
 'formal_performance_read',false,'scope',S.scope,'source_evidence',src,'figure',item, ...
 'source_svg_sha256',ff_hash(fullfile(out,'benchmark_B03_actual_packet_bridge.svg')));
paths=[string(fullfile(src,{'summary.json','diagnostic_evidence.mat','original_packet_fields.csv','axis_packet_fields.csv','scientific_output_fields.csv','plus_axis_packet.mat','minus_axis_packet.mat'})), ...
 string(mfilename('fullpath')+".m"),string(fullfile(stage,'figures_formal',{'ff_export.m','ff_style_math_text.m','ff_hash.m','ff_writejson.m'}))];
certfiles=dir(fullfile(stage,'certificate','src','*.m'));
for j=1:numel(certfiles),paths(end+1)=string(fullfile(certfiles(j).folder,certfiles(j).name));end
paths(end+1)=string(fullfile(stage,'certificate','tests','run_p2_actual_packet_bridge.m'));
M=table(paths',arrayfun(@(p)string(ff_hash(p)),paths'),'VariableNames',{'path','sha256'});
writetable(M,fullfile(out,'benchmark_B03_actual_packet_bridge_source_sha256.csv'));
ff_writejson(fullfile(out,'benchmark_B03_actual_packet_bridge_run_summary.json'),report);
disp(report);
end
function T=addstage(T,name),T.stage=repmat(name,height(T),1);end
function T=readledger(path)
opts=delimitedTextImportOptions('NumVariables',2);opts.DataLines=[2 Inf];opts.Delimiter=',';
opts.VariableNames={'field','equal'};opts.VariableTypes={'string','double'};T=readtable(path,opts);
end
function panel(ax,l,s),title(ax,[l '  ' s],'FontSize',10,'FontWeight','bold','HorizontalAlignment','left');ax.TitleHorizontalAlignment='left';ax.TickDir='out';end
function boxtext(ax,p,txt,c)
rectangle(ax,'Position',p,'EdgeColor',c,'FaceColor',1-.04*(1-c),'LineWidth',1);
text(ax,p(1)+p(3)/2,p(2)+p(4)/2,txt,'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',8.5);
end
function arrowline(ax,x,y,c)
plot(ax,x,y,'-','Color',c,'LineWidth',1.1);d=[diff(x) diff(y)];d=d/norm(d);n=[-d(2) d(1)];
p=[x(2) y(2)];v=[p;p-.035*d+.014*n;p-.035*d-.014*n];patch(ax,v(:,1),v(:,2),c,'EdgeColor','none');
end
