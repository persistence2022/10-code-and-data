function baseline=nullspace_baseline(qraw,q,H,full,envelope,scratch,m)
baseline=struct('bytes',NaN,'serialization_seconds',NaN,'tail_root_seconds',NaN, ...
    'field_bound',nan(1,numel(m)),'channels',NaN);
if size(H,2)~=54,return;end
pkgEnvelope=envelope;pkgEnvelope.retained_original_channel_indices=uint32(1:48);
pkgEnvelope.interface='deterministic structural response subspace';
pkg=fatigue.measure_package(fullfile(scratch,'STRUCTURAL48.mat'), ...
    struct('q',qraw(:,1:48),'envelope',pkgEnvelope),false);
t=tic;[R,budget]=cert_rf_root(q(:,49:54),m);
E=abs(H(:,49:54))*(R+budget);
E=E+cert_gamma(6)*(abs(H(:,49:54))*(R+budget));
dotAllowance=(cert_gamma(48)+cert_gamma(54))*(abs(H(:,1:48))*max(abs(q(:,1:48)),[],1)') ...
    +cert_gamma(54)*(abs(H(:,49:54))*max(abs(q(:,49:54)),[],1)');
E=E+cert_linf_root_bound(dotAllowance,size(q,1),m);
E=E+64*eps*size(q,1)*(2*full.roots+E);
lower=max(0,full.roots-E).^m/envelope.duration_s*(1-32*eps);
upper=(full.roots+E).^m/envelope.duration_s*(1+32*eps);
baseline.field_bound=max(max(full.J-lower,upper-full.J),[],1)./max(max(full.J,[],1),realmin);
baseline.bytes=pkg.bytes;baseline.serialization_seconds=pkg.write_seconds;
baseline.tail_root_seconds=toc(t);baseline.channels=48;
end
