function draw_display_figures()
out=fileparts(mfilename('fullpath'));base=fullfile(fileparts(fileparts(out)),'analysis');
src=fullfile(base,'figures_formal','results','evaluation');
ids="F05_information_increment";
checks=cell(1,numel(ids));
for ii=1:numel(ids)
 id=ids(ii);dest=fullfile(out,'publication',id);f=openfig(fullfile(src,id+".fig"),'invisible');
 objs=[findall(f,'Type','line');findall(f,'Type','scatter');findall(f,'Type','patch')];
 before=cell(numel(objs),1);props={'XData','YData','ZData','CData'};
 for j=1:numel(objs),for p=1:numel(props),if isprop(objs(j),props{p}),before{j}.(props{p})=objs(j).(props{p});end,end,end
 ax=findall(f,'Type','axes');
 if ii==1
  for j=1:numel(ax)
   label=string(ax(j).Title.String);
   if startsWith(label,"e "),ax(j).Title.String='e  Multistation: own {\it m} = 3 ranks';ax(j).Title.Interpreter='tex';ea=ax(j);end
   if startsWith(label,"f "),ax(j).Title.String='f  Single interface: own {\it m} = 3 ranks';ax(j).Title.Interpreter='tex';end
   if startsWith(label,"e ")||startsWith(label,"f ")
    ax(j).XLabel.String='Group acceptance at {\it m} = 3';ax(j).XLabel.Interpreter='tex';
    ax(j).YLabel.String='{\it m} = 5 acceptance at own {\it m} = 3 rank';ax(j).YLabel.Interpreter='tex';
   end
  end
  hold(ea,'on');
  h(1)=plot(ea,nan,nan,'-','Color',[.8353 .3686 0],'LineWidth',1.5);
  h(2)=plot(ea,nan,nan,'-','Color',[0 .4471 .6980],'LineWidth',1.5);
  for k=1:4,mk={'o','s','^','d'};h(k+2)=plot(ea,nan,nan,mk{k},'Color',[.25 .25 .25],'LineWidth',1.1,'MarkerSize',4.5);end
  lg=legend(ea,h,{'PCA (colour)','POD (colour)','Axis (e,f)','Joint8 (e,f)','Axis + anchors (e,f)','Joint8 + anchors (e,f)'},'NumColumns',3,'Box','off','FontSize',8.5);
  lg.Layout.Tile='south';f.Position(4)=18;
 else
  for j=1:numel(ax)
   label=string(ax(j).Title.String);
   if startsWith(label,"c "),ea=ax(j);end
  end
  hold(ea,'on');
  h(1)=plot(ea,nan,nan,'-','Color',[0 .62 .451],'LineWidth',1.5);
  h(2)=plot(ea,nan,nan,'-','Color',[.902 .624 0],'LineWidth',1.5);
  h(3)=plot(ea,nan,nan,'-','Color',[.78 .78 .78],'LineWidth',1.5);
  lg=legend(ea,h,{'Certified inner set','Outer set only','Outside outer set'},'NumColumns',3,'Box','off','FontSize',8.5);lg.Layout.Tile='south';f.Position(4)=17.5;
 end
 count=0;
 for j=1:numel(objs)
  for p=1:numel(props)
   if isfield(before{j},props{p}),assert(isequaln(before{j}.(props{p}),objs(j).(props{p})),'Extension:DisplayDataChanged','Original numeric graphics changed.');count=count+1;end
  end
 end
 set(findall(f,'-property','FontName'),'FontName','Times New Roman');
 f.PaperUnits='centimeters';f.PaperSize=f.Position(3:4);f.PaperPosition=[0 0 f.Position(3:4)];f.PaperPositionMode='manual';f.Renderer='painters';
 savefig(f,fullfile(dest,id+".fig"));print(f,fullfile(dest,id+".svg"),'-dsvg');print(f,fullfile(dest,id+".pdf"),'-dpdf','-painters');print(f,fullfile(dest,id+".png"),'-dpng','-r300');
 svg=fileread(fullfile(dest,id+".svg"));svg=regexprep(svg,'width="([0-9.]+)" height="([0-9.]+)"',sprintf('width="180mm" height="%.8gmm" viewBox="0 0 $1 $2"',10*f.Position(4)),'once');
 fp=fopen(fullfile(dest,id+".svg"),'w','n','UTF-8');fprintf(fp,'%s',svg);fclose(fp);
 assert(isempty(regexp(svg,'<image[ >]','once')));assert(numel(regexp(svg,'<text[ >]'))>20);
 checks{ii}=struct('figure',char(id),'original_data_objects',numel(objs),'unchanged_numeric_properties',count,'numeric_data_exactly_unchanged',true,'svg_text_nodes',numel(regexp(svg,'<text[ >]')),'svg_image_nodes',0);
 close(f);clear h;
end
summary=struct('status','PASS_DISPLAY_ONLY_NUMERICAL_INVARIANCE','actual_matlab_version',version,'timestamp',char(datetime('now')),'figures',[checks{:}]);
disp(summary);
end
