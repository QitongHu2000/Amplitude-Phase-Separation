function fig = figure_06()
% Pointwise shifted Dyson remainder for the order retained through M.
    folder = fileparts(mfilename('fullpath'));
    lambda = [1 2 4];
    x = 0.25;
    M = (2:2:50)';
    y = log(M);
    style = aps_plot_style();
    data = table();
    colors = [style.phase; style.nonshifted; aps_color('#5ca4d0')];
    fits = [aps_color('#c54102'); aps_color('#157f3b'); style.amplitude];
    fig = figure('Units','points','Position',[100 100 295 219]);
    layout = tiledlayout(fig,1,1,'TileSpacing','compact','Padding','compact');
    ax = nexttile(layout);
    hold(ax,'on');
    % The boundary lines have prescribed slopes. Only the colored lines
    % use a least-squares fit. Draw the guides over the complete domain.
    scan = [0,5.25];
    top = 1.6358 + scan/2;
    bottom = scan - 1.2069;
    fill(ax,[scan,fliplr(scan)],[top,fliplr(bottom)],0.91*[1,1,1], ...
        'EdgeColor','none','HandleVisibility','off');
    plot(ax,scan,top,'--',scan,bottom,'--','Color',aps_color('#aaaaaa'), ...
        'LineWidth',style.line,'HandleVisibility','off');
    curves = gobjects(1,numel(lambda));
    for j = 1:numel(lambda)
        a = lambda(j);
        % exp(-a*x) P(M+1,a*(1-x)), with P the lower regularized gamma.
        % gammainc avoids subtracting two nearly equal numbers.
        tail = exp(-a*x)*gammainc(a*(1-x),M+1,'lower');
        u = log(-log(tail));
        assert(all(isfinite(u) & u>=scan(1) & u<=scan(2)));
        p = polyfit(u,y,1);
        yfit = polyval(p,u);
        curves(j) = plot(ax,u,y,'o-','Color',colors(j,:), ...
            'LineWidth',style.line,'MarkerSize',style.marker,'MarkerFaceColor','none');
        plot(ax,u,yfit,'--','Color',fits(j,:),'LineWidth',style.line);
        col = ones(size(M));
        frame = table(a*col,x*col,M,M+1,tail,u,y,yfit,p(1)*col,p(2)*col, ...
            'VariableNames',{'lambda','x','M','first_omitted','tail','loglog_inverse_tail', ...
            'log_M','fit_log_M','slope','intercept'});
        data = [data; frame]; %#ok<AGROW>
    end
    ylabel(ax,'$\log M$','Interpreter','latex','FontSize',style.label);
    xlabel(ax,'$\log\log \varepsilon^{-1}$','Interpreter','latex','FontSize',style.label);
    set(ax,'XLim',scan,'YLim',[0 4.32],'XTick',0:5,'YTick',0:4, ...
        'TickDir','out','Box','on','TickLabelInterpreter','latex','FontSize',style.axes);
    pbaspect(ax,[1 1 1]);
    text(ax,0.38,2.98,'$\textrm{Slope}\ 1/2$','Interpreter','latex', ...
        'FontSize',style.axes-1,'Color',[0.4 0.4 0.4]);
    text(ax,3.02,0.99,'$\textrm{Slope}\ 1$','Interpreter','latex', ...
        'FontSize',style.axes-1,'Color',[0.4 0.4 0.4]);
    lg = aps_legend(ax,curves,{'$\lambda=1$','$\lambda=2$','$\lambda=4$'});
    lg.Layout.Tile = 'east';
    hold(ax,'off');
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    drawnow;
    writetable(data,fullfile(folder,'figure_06_data.csv'));
    exportgraphics(fig,fullfile(folder,'figure_06.pdf'),'ContentType','vector');
end
