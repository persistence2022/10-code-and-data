function draw_spatial_sets()
out=fileparts(mfilename('fullpath'));stage=fileparts(out);base=fullfile(fileparts(stage),'analysis');
oldroot=fullfile(base,'figures_formal','results','evaluation');newroot=fullfile(stage,'exact_sets','results');dest=fullfile(out,'publication','F08_spatial_certificates');
id='F08_spatial_certificates';P=readtable(fullfile(newroot,[id '_data_points.csv']),'Delimiter',',','VariableNamingRule','preserve','TextType','string');
M=readtable(fullfile(newroot,[id '_data_members.csv']),'Delimiter',',','VariableNamingRule','preserve','TextType','string');
P0=readtable(fullfile(oldroot,[id '_data_points.csv']),'Delimiter',',','VariableNamingRule','preserve','TextType','string');
assert(isequal(P.record_id,P0.record_id)&&isequal(P.point_index,P0.point_index));
fields={'J_full','J_pred','lower','upper','outer'};for j=1:numel(fields),assert(isequal(P.(fields{j}),P0.(fields{j})),'Extension:FieldChanged','Unexpected change outside inner-set definition.');end
assert(all(P.inner>=P0.inner));assert(all(P.inner<=P.outer));
G=readtable(fullfile(base,'mechanics','physical_member_geometry_224.csv'),'Delimiter',',','VariableNamingRule','preserve','TextType','string');
f=openfig(fullfile(oldroot,[id '.fig']),'invisible');ax=findall(f,'Type','axes');ids=["DLC12d0v12s1","DLC24Ad0v14s1","DLC64d0v22s1"];letter=["c ","f ","i "];colmap=[.83 .83 .83;.9 .65 .15;0 .620 .451];checked=0;
for r=1:3
 a=[];for j=1:numel(ax),if startsWith(string(ax(j).Title.String),letter(r)),a=ax(j);end,end;assert(~isempty(a));
 lines=findall(a,'Type','line');assert(numel(lines)==224);
 q=M(M.record_id==ids(r),:);assert(height(q)==224);
 phi=deg2rad(28);xp=[G.XI_m*cos(phi)-G.YI_m*sin(phi),G.XJ_m*cos(phi)-G.YJ_m*sin(phi)];yp=[G.ZI_m,G.ZJ_m];
 for j=1:numel(lines)
  x=lines(j).XData;y=lines(j).YData;
  err=max(abs(xp-x),[],2)+max(abs(yp-y),[],2);hit=find(err<1e-9);assert(numel(hit)==1,'Extension:GeometryMatch','Nonunique native-geometry match.');
  member=G.Member(hit);v=q(q.Member==member,:);assert(height(v)==1);
  cat=double(v.contains_outer);if v.contains_inner,cat=2;end
  lines(j).Color=colmap(cat+1,:);checked=checked+1;
 end
 if r==1
  hold(a,'on');h(1)=plot(a,nan,nan,'-','Color',colmap(3,:),'LineWidth',1.5);h(2)=plot(a,nan,nan,'-','Color',colmap(2,:),'LineWidth',1.5);h(3)=plot(a,nan,nan,'-','Color',colmap(1,:),'LineWidth',1.5);
  lg=legend(a,h,{'Guaranteed inner set','Possible outer set only','Outside outer set'},'NumColumns',3,'Box','off','FontSize',8.5);lg.Layout.Tile='south';
 end
end
set(findall(f,'-property','FontName'),'FontName','Times New Roman');f.Position(4)=17.5;f.PaperUnits='centimeters';f.PaperSize=f.Position(3:4);f.PaperPosition=[0 0 f.Position(3:4)];f.PaperPositionMode='manual';f.Renderer='painters';
savefig(f,fullfile(dest,[id '.fig']));print(f,fullfile(dest,[id '.svg']),'-dsvg');print(f,fullfile(dest,[id '.pdf']),'-dpdf','-painters');print(f,fullfile(dest,[id '.png']),'-dpng','-r300');
svg=fileread(fullfile(dest,[id '.svg']));svg=regexprep(svg,'width="([0-9.]+)" height="([0-9.]+)"','width="180mm" height="175mm" viewBox="0 0 $1 $2"','once');fp=fopen(fullfile(dest,[id '.svg']),'w','n','UTF-8');fprintf(fp,'%s',svg);fclose(fp);
assert(isempty(regexp(svg,'<image[ >]','once')));assert(numel(regexp(svg,'<text[ >]'))>20);close(f);
copyfile(fullfile(newroot,[id '_data_points.csv']),fullfile(dest,[id '_data_points.csv']));copyfile(fullfile(newroot,[id '_data_members.csv']),fullfile(dest,[id '_data_members.csv']));
v=struct('actual_matlab_version',version,'matched_native_member_segments',checked,'evaluated_point_instances',height(P),'points_per_record',5376,'guaranteed_inner_points',sum(P.inner),'formula','lower_i >= (1-tau)*max_{j not equal i}(upper_j)','scope','Exact guaranteed near-critical set of an independent nonnegative demand interval box at each selected rank.');
fp=fopen(fullfile(out,'spatial_set_definition.json'),'w','n','UTF-8');fprintf(fp,'%s',jsonencode(v,PrettyPrint=true));fclose(fp);disp(v);
end
