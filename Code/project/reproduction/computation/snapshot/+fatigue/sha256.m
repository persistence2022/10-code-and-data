function h=sha256(value,kind)
if nargin<2,kind='bytes';end
md=java.security.MessageDigest.getInstance('SHA-256');
if strcmp(kind,'file')
    f=fopen(value,'rb');assert(f>0);cleanup=onCleanup(@()fclose(f));
    while ~feof(f),b=fread(f,8*1024*1024,'*uint8');md.update(b);end
else
    md.update(uint8(value));
end
b=typecast(md.digest(),'uint8');h=lower(reshape(dec2hex(b,2).',1,[]));
end
