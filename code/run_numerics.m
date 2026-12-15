function run_numerics()
% Regenerate the data and vector graphics for Sections 5.1–5.3 (Figures 2–4).
    folder = fileparts(mfilename('fullpath'));
    addpath(folder,fullfile(folder,'figure_02'),fullfile(folder,'figure_03'),fullfile(folder,'figure_04'));
    previous = get(groot,'DefaultFigureVisible');
    restore = onCleanup(@() set(groot,'DefaultFigureVisible',previous)); %#ok<NASGU>
    set(groot,'DefaultFigureVisible','off');
    plots = {@figure_02,@figure_03,@figure_04};
    expected_axes = [8,8,3];
    expected_legends = [1,1,1];
    style = aps_plot_style();
    for j = 1:numel(plots)
        fig = plots{j}();
        axes_list = findall(fig,'Type','axes');
        assert(numel(axes_list)==expected_axes(j));
        for k = 1:numel(axes_list)
            ratio = axes_list(k).PlotBoxAspectRatio;
            assert(abs(ratio(1)/ratio(2)-1)<1e-12,'Expected a square data panel.');
        end
        legends = findall(fig,'Type','legend');
        assert(numel(legends)==expected_legends(j));
        for lg = legends(:)'
            assert((strcmp(lg.Location,'southoutside') || isequal(lg.Layout.Tile,'south')) ...
                && strcmp(lg.Orientation,'vertical') ...
                && strcmp(lg.Box,'on') && strcmp(lg.Interpreter,'latex') ...
                && lg.NumColumns==1 && lg.FontSize==style.legend);
        end
        close(fig);
    end
end
