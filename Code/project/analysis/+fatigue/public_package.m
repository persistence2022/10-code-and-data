function measured=public_package(path,public)
if isfile(path)
    prior=load(path,'public');assert(isequaln(prior.public,public),'Shared basis package changed inside frozen run');
    info=dir(path);measured=struct('bytes',info.bytes,'write_seconds',0);
else
    measured=fatigue.measure_package(path,struct('public',public),true);
end
measured.sha256=fatigue.sha256(path,'file');
end
