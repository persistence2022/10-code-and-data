function item=ff_export(f,out,id,caption,finding,hypothesis,data)
base=fullfile(out,id);f.Renderer='painters';f.InvertHardcopy='off';
set(findall(f,'-property','FontName'),'FontName','Times New Roman');
fonts=findall(f,'-property','FontSize');for j=1:numel(fonts),if fonts(j).FontSize<8.5,fonts(j).FontSize=8.5;end,end
set(findall(f,'-property','Interpreter'),'Interpreter','none');
set(findall(f,'-property','TickLabelInterpreter'),'TickLabelInterpreter','none');
ax=findall(f,'Type','axes');for j=1:numel(ax)
 if strcmp(ax(j).XScale,'linear'),ax(j).XAxis.Exponent=0;end
 if strcmp(ax(j).YScale,'linear'),ax(j).YAxis.Exponent=0;end
end
mathText=ff_style_math_text(f);
named=findall(f,'-property','DisplayName');for j=1:numel(named),named(j).DisplayName=strrep(named(j).DisplayName,'response_POD','POD');end
legends=findall(f,'Type','legend');for j=1:numel(legends),legends(j).String=strrep(legends(j).String,'response_POD','POD');end
f.PaperUnits='centimeters';f.PaperSize=f.Position(3:4);f.PaperPosition=[0 0 f.Position(3:4)];f.PaperPositionMode='manual';
savefig(f,base+".fig");print(f,base+".pdf",'-dpdf','-painters');print(f,base+".svg",'-dsvg');print(f,base+".png",'-dpng','-r300');
svg=fileread(base+".svg");assert(isempty(regexp(svg,'<image[ >]','once')),'FF:RasterInSVG','Raster image found in %s',id);
assert(numel(regexp(svg,'<text[ >]'))>5,'FF:TextOutlined','Insufficient native SVG text in %s',id);
viewport=sprintf('width="%.8gmm" height="%.8gmm" viewBox="0 0 $1 $2"',10*f.Position(3),10*f.Position(4));
svg=regexprep(svg,'width="([0-9.]+)" height="([0-9.]+)"',viewport,'once');fp=fopen(base+".svg",'w','n','UTF-8');fprintf(fp,'%s',svg);fclose(fp);
if istable(data),writetable(data,base+"_data.csv");else
 names=fieldnames(data);for j=1:numel(names),writetable(data.(names{j}),base+"_data_"+names{j}+".csv");end
end
item=struct('id',id,'caption',caption,'key_finding',finding,'hypothesis',hypothesis,'width_cm',f.Position(3),'height_cm',f.Position(4), ...
 'axes',numel(findall(f,'Type','axes')),'line_objects',numel(findall(f,'Type','line')), ...
 'patch_objects',numel(findall(f,'Type','patch')),'text_objects',numel(findall(f,'Type','text')), ...
 'svg_text_nodes',numel(regexp(svg,'<text[ >]')),'svg_image_nodes',0,'math_text_objects',{mathText});
ff_writejson(base+"_evidence.json",item);
fp=fopen(base+"_caption.md",'w','n','UTF-8');fprintf(fp,'%s\n\n%s\n',caption,finding);fclose(fp);
close(f);
end
