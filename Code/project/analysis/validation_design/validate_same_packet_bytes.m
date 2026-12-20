function validate_same_packet_bytes()
here=fileparts(mfilename('fullpath'));out=fullfile(here,'benchmark');
S=load(fullfile(out,'benchmark_native.mat'),'cfg','pairrows');cfg=S.cfg;rows=S.pairrows;
t=linspace(0,cfg.duration_s,cfg.samples)';a=-cos(2*pi*t);
joint=struct([]);
for j=1:2
    if j==1, name='A';z=a;rho=[rows.residual_root_A];else,name='B';z=-a;rho=[rows.residual_root_B];end
    fid=fopen(fullfile(out,['same_packet_' name '.bin']),'w','ieee-le');
    fwrite(fid,uint8('RFPAIR01'),'uint8');fwrite(fid,uint64(numel(a)),'uint64');
    fwrite(fid,cfg.duration_s,'double');fwrite(fid,uint32(cfg.exponents),'uint32');
    fwrite(fid,a,'double');fwrite(fid,rho,'double');fclose(fid);
    c=rainflow(a+z);v=zeros(1,2);
    for mm=1:2,m=cfg.exponents(mm);v(mm)=sum(c(:,1).*c(:,2).^m)^(1/m);end
    row=struct('input',name,'joint_root_m3',v(1),'joint_root_m5',v(2),'joint_extra_numeric_bytes',16);
    if isempty(joint),joint=row;else,joint(end+1)=row;end
end
writetable(struct2table(joint),fullfile(out,'pair_joint_information.csv'));
fid=fopen(fullfile(out,'same_packet_A.bin'),'r');A=fread(fid,Inf,'*uint8');fclose(fid);
fid=fopen(fullfile(out,'same_packet_B.bin'),'r');B=fread(fid,Inf,'*uint8');fclose(fid);
assert(isequal(A,B),'Packets must be byte-identical.');
assert(joint(1).joint_root_m3>0&&joint(2).joint_root_m3==0);
result=struct('bytes_each',numel(A),'byte_identical',isequal(A,B),'actual_matlab',version, ...
 'format','little-endian: ASCII RFPAIR01 (8), uint64 N (8), double duration (8), uint32 m[2] (8), double retained[N], double residual roots[2]', ...
 'joint_information','Two additional double roots of retained+residual distinguish this specified pair; not a universal reconstruction guarantee.');
fid=fopen(fullfile(out,'same_packet_serialization.json'),'w','n','UTF-8');fprintf(fid,'%s',jsonencode(result,'PrettyPrint',true));fclose(fid);
end
