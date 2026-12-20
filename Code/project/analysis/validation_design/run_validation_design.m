function run_validation_design()
run_structure_information_benchmark;
validate_same_packet_bytes;
plot_structure_information_benchmark;
verify_benchmark_native_figures;
end

function verify_benchmark_native_figures()
folder=fullfile(fileparts(mfilename('fullpath')),'figures');
names={'benchmark_B01_same_packet.fig','benchmark_B02_mechanism_decomposition.fig'};
for i=1:numel(names)
    path=fullfile(folder,names{i});
    assert(isfile(path),'Benchmark:MissingFigure','Missing %s.',names{i});
    fig=openfig(path,'invisible');
    closeFigure=onCleanup(@()close(fig));
    fig.PaperUnits='centimeters';
    n=numel(findall(fig,'Type','axes'));
    assert(n>=3 && numel(findall(fig,'Type','text'))>=2*n && ...
        numel(findall(fig,'Type','line'))>=2 && abs(fig.PaperSize(1)-18)<1e-8, ...
        'Benchmark:FigureContent','Unexpected geometry or content in %s.',names{i});
    clear closeFigure
end
end
