function writejson(path,value)
f=fopen(path,'w','n','UTF-8');assert(f>0,'Cannot write %s',path);
c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(value,'PrettyPrint',true));
end
