function fig = figure_04()
% Fig. 4. Resource budgets for the noncommuting Bloch generator.
    folder = fileparts(mfilename('fullpath'));
    data = aps_resource_scan();
    writetable(data,fullfile(folder,'figure_04_data.csv'));
    save(fullfile(folder,'figure_04_data.mat'),'data');

    % At three quarters of the text width these axes match Fig. 3's 125-point squares.
    page_size = [525,246];
    fig = figure('Units','points','Position',[0,0,page_size]);
    layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
    style = aps_plot_style();
    phase_color = style.phase;
    amp_color = style.amplitude;
    exact_color = style.reference;
    panels = ["time","dissipation","precision"];
    titles = {'$\textbf{(a)}\; \textrm{Evolution time}$', ...
        '$\textbf{(b)}\; \textrm{Dissipative scale}$', ...
        '$\textbf{(c)}\; \textrm{State accuracy}$'};
    xlabels = {'$t$','$A_{1,\max}t$','$\varepsilon$'};
    for i = 1:3
        ax = nexttile(layout);
        hold(ax,'on');
        set(ax,'XScale','log','YScale','log','TickDir','out','TickLabelInterpreter','latex', ...
            'Box','on','XTickLabelRotation',0);
        pbaspect(ax,[1 1 1]);
        rows = data(data.sweep==panels(i),:);
        p = rows(rows.method=="Phase-driven",:);
        a = rows(rows.method=="Amplitude-driven",:);
        hp = curve(ax,p,'o-',phase_color,style);
        ha = curve(ax,a,'s-',amp_color,style);
        if i==1
            ax.XTick = [0.1,1,10,100];
            f = rows(rows.method=="Amplitude-driven (fixed M)",:);
            hf = plot(ax,f.x,f.queries,'--','Color',amp_color,'LineWidth',1.5);
            guide_x = [10,100];
            h1 = plot(ax,guide_x,0.21*p.queries(end)*guide_x/100,'-.','Color',[0.4 0.4 0.4], ...
                'LineWidth',1.1);
            h2 = plot(ax,guide_x,0.29*f.queries(end)*sqrt(guide_x/100),':','Color',[0.4 0.4 0.4], ...
                'LineWidth',1.5);
            legend_axes = ax;
            handles = [hp,ha,hf,h1,h2];
        elseif i==2
            ax.XTick = [0.1,1,10,100,1000];
        elseif i==3
            lt = rows(rows.method=="Lie--Trotter",:);
            curve(ax,lt,'v-',exact_color,style);
            set(ax,'XDir','reverse','XTick',[1e-8,1e-6,1e-4,1e-2]);
        end
        xlabel(ax,xlabels{i},'Interpreter','latex','FontSize',style.label);
        if i==1, ylabel(ax,'Expected query budget','Interpreter','latex','FontSize',style.label); end
        title(ax,titles{i},'Interpreter','latex','FontSize',style.title);
        ax.FontSize = style.axes;
        xlim(ax,[min(p.x),max(p.x)]);
        if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    end
    trotter_key = plot(legend_axes,NaN,NaN,'v-','Color',exact_color,'LineWidth',style.line, ...
        'MarkerSize',style.marker,'MarkerFaceColor','none');
    lg = aps_legend(legend_axes,[handles(1:3),trotter_key,handles(4:5)], ...
        {'Phase-driven shifted','Amplitude-driven','Amplitude-driven (fixed $M$)', ...
        'Lie--Trotter','Slope $1$','Slope $1/2$'});
    lg.Layout.Tile = 'south';
    set(fig,'PaperPositionMode','auto');
    drawnow;
    exportgraphics(fig,fullfile(folder,'figure_04.pdf'),'ContentType','vector', ...
        'Padding','figure','Units','points','Width',page_size(1),'Height',page_size(2));
end

function h = curve(ax,rows,line_spec,color,style)
    marks = unique([1:3:height(rows),height(rows)]);
    h = plot(ax,rows.x,rows.queries,line_spec,'Color',color,'MarkerIndices',marks, ...
        'LineWidth',style.line,'MarkerSize',style.marker,'MarkerFaceColor','none');
end
