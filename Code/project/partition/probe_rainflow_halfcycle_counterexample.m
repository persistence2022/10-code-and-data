out = fileparts(mfilename('fullpath'));
x = [0;3;3;4;4]; y = [0;0;-2;-2;-4]; histories = {x,y,x+y};
m = 3;
fullonly_D = zeros(1,3); withhalf_D = zeros(1,3); cycles = cell(1,3);
for j = 1:3
    c = rainflow(histories{j});
    cycles{j} = c;
    withhalf_D(j) = sum(c(:,1).*c(:,2).^m);
    full = c(:,1)==1;
    fullonly_D(j) = sum(c(full,1).*c(full,2).^m);
end
assert(max(abs(withhalf_D-[32,32,28]))<1e-12,'Unexpected half-cycle count');
assert(max(abs(fullonly_D-[0,0,1]))<1e-12,'Unexpected closed-cycle count');
r = struct('status','PASS_BOUNDED_COUNTEREXAMPLE','m',m, ...
    'x',x','y',y','sum',(x+y)', ...
    'withhalf_D',withhalf_D,'fullonly_D',fullonly_D, ...
    'withhalf_triangle_satisfied',withhalf_D(3)^(1/m)<=sum(withhalf_D(1:2).^(1/m)), ...
    'fullonly_triangle_violated',fullonly_D(3)^(1/m)>sum(fullonly_D(1:2).^(1/m)), ...
    'actual_matlab_version',version,'rainflow_function',which('rainflow'), ...
    'scope','Synthetic endpoint-convention counterexample only; not proof or project dataset validation');
fid = fopen(fullfile(out,'matlab_halfcycle_counterexample_results.json'),'w','n','UTF-8');
assert(fid>=0,'Cannot create result');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(r,PrettyPrint=true));
disp(jsonencode(r,PrettyPrint=true));
