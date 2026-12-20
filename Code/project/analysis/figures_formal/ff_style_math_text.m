function changed=ff_style_math_text(f)
objects=findall(f,'Type','text');changed=struct('original',{},'rendered',{});
for j=1:numel(objects)
 raw=objects(j).String;if isempty(raw),continue;end
 original=string(raw);rendered=original;
 for k=1:numel(rendered)
  rendered(k)=regexprep(rendered(k),'(?<![A-Za-z0-9_])m(?= *=)','{\\it m}');
  rendered(k)=regexprep(rendered(k),'(?<![A-Za-z0-9_])J(?= / peak)','{\\it J}');
  rendered(k)=regexprep(rendered(k),'(?<=rank )k(?![A-Za-z0-9_])','{\\it k}');
 end
 if ~isequal(original,rendered)
  if ischar(raw),objects(j).String=char(rendered);else,objects(j).String=cellstr(rendered);end
  objects(j).Interpreter='tex';
  changed(end+1)=struct('original',{cellstr(original)},'rendered',{cellstr(rendered)});
 end
end
end
