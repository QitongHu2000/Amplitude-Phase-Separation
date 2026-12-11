function lg = aps_legend(ax,handles,labels)
% Use the original trajectory/error legend style in every Section V panel.
    style = aps_plot_style();
    % Reserve a little trailing space for the LaTeX text in vector exports.
    labels = cellfun(@(s) [s,' $\quad$'],labels,'UniformOutput',false);
    lg = legend(ax,handles,labels,'Interpreter','latex','Location','southoutside', ...
        'Orientation','vertical','NumColumns',1,'FontSize',style.legend, ...
        'Box','on','AutoUpdate','off');
end
