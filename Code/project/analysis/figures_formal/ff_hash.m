function h=ff_hash(path)
f=fopen(path,'rb');assert(f>0);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(f),md.update(fread(f,1048576,'*uint8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
