function ff_writejson(path,s)
f=fopen(path,'w','n','UTF-8');assert(f>0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(s,'PrettyPrint',true));
end
