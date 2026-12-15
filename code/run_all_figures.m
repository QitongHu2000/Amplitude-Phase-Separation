function run_all_figures(rebuild_diagram)
% Rebuild figures and run numerical consistency checks.
% run_all_figures(false) skips the standalone TeX compilation of Figure 5.
    if nargin==0, rebuild_diagram = true; end
    root = fileparts(mfilename('fullpath'));
    previousPath = path;
    previous = get(groot,'DefaultFigureVisible');
    restore = onCleanup(@() restore_context(previous,previousPath)); %#ok<NASGU>
    set(groot,'DefaultFigureVisible','off');
    addpath(root);
    for j = 1:8, addpath(fullfile(root,sprintf('figure_%02d',j))); end
    close(figure_01());
    run_numerics();
    if rebuild_diagram, figure_05(); end
    drawings = {@figure_06,@figure_07,@figure_08};
    count = [1,1,3];
    for j = 1:numel(drawings)
        fig = drawings{j}();
        axs = findall(fig,'Type','axes');
        assert(numel(axs)==count(j) && numel(findall(fig,'Type','legend'))==1);
        for ax = axs(:)'
            a = ax.PlotBoxAspectRatio;
            assert(abs(a(1)/a(2)-1)<1e-12);
        end
        close(fig);
    end
    verify_numerics(true);
end
function restore_context(value,previousPath)
    set(groot,'DefaultFigureVisible',value);
    path(previousPath);
end
