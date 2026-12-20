function report=reproduction_rehash_table(manifest,root,pathColumn)
T=readtable(manifest,'Delimiter',',','TextType','string','VariableNamingRule','preserve','Encoding','UTF-8');
t=tic;bytes=0;
for i=1:height(T)
 rel=T.(pathColumn)(i);assert(~startsWith(rel,"/")&&~contains(rel,":")&&~any(split(replace(rel,"\","/"),"/")==".."),'Reproduction:UnsafeRelativePath','Dependency paths must remain relative to the registered root.');
 path=fullfile(root,rel);assert(isfile(path),'Reproduction:MissingDependency','Missing: %s',path);
 assert(strcmpi(reproduction_sha256(path,'file'),T.sha256(i)),'Reproduction:ChangedDependency','SHA mismatch: %s',path);
 item=dir(path);bytes=bytes+item.bytes;
 if height(T)>500&&mod(i,1000)==0,fprintf('SHA %d/%d %.1f s\n',i,height(T),toc(t));end
end
report=struct('manifest_sha256',reproduction_sha256(manifest,'file'),'files',height(T),'bytes',bytes,'seconds',toc(t),'all_match',true);
end
