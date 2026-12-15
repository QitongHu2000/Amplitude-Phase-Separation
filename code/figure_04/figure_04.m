function fig = figure_04()
% Fig. 4. Resource budgets for the noncommuting Bloch generator.
    folder = fileparts(mfilename('fullpath'));
    data = aps_resource_scan();
    % MATLAB stores powers of two exactly. Preserve every decimal digit
    % through 2^75 and provide the binary exponent for CSV readers.
    exported = data;
    used = data.NA>0;
    exported.NA_bits = zeros(height(data),1);
    exported.NA_bits(used) = round(log2(data.NA(used)));
    assert(all(data.NA(used)==2.^exported.NA_bits(used)));
    exported.NA = compose('%.0f',data.NA);
    writetable(exported,fullfile(folder,'figure_04_data.csv'));
    write_summary(data,folder);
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
            ax.XTick = 10.^(-4:-1);
            f = rows(rows.method=="Amplitude-driven (fixed M)",:);
            hf = plot(ax,f.x,f.queries,'--','Color',amp_color,'LineWidth',1.5);
            [h1,h2] = slope_guides(ax,p,f);
            legend_axes = ax;
            handles = [hp,ha,hf,h1,h2];
        elseif i==2
            ax.XTick = 10.^(0:3);
            slope_guides(ax,p,a);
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

function [h1,h2] = slope_guides(ax,phase,amplitude)
    % Draw both guides across the full scan. Only the last decade is fitted.
    x = [min(phase.x),max(phase.x)];
    relative_x = x/x(end);
    gray = [0.4 0.4 0.4];
    h1 = plot(ax,x,phase.queries(end)/4*relative_x,'-.','Color',gray,'LineWidth',1.1);
    h2 = plot(ax,x,amplitude.queries(end)*4*sqrt(relative_x),':','Color',gray,'LineWidth',1.5);
end

function h = curve(ax,rows,line_spec,color,style)
    marks = unique([1:3:height(rows),height(rows)]);
    h = plot(ax,rows.x,rows.queries,line_spec,'Color',color,'MarkerIndices',marks, ...
        'LineWidth',style.line,'MarkerSize',style.marker,'MarkerFaceColor','none');
end

function write_summary(data,folder)
    % The final decade consists of eleven grid points, including endpoints.
    report = struct([]);
    for s = unique(data.sweep,'stable')'
        rows = data(data.sweep==s,:);
        for method = unique(rows.method,'stable')'
            r = rows(rows.method==method,:);
            slope = NaN; growth = NaN;
            if s=="precision"
                j = 1:height(r);
                growth = r.queries(end)/r.queries(1);
            else
                j = (height(r)-10):height(r);
                assert(abs(r.x(end)/r.x(j(1))-10)<1e-10);
                fit = polyfit(log(r.x(j)),log(r.queries(j)),1);
                slope = fit(1);
            end
            report(end+1).sweep = s; %#ok<AGROW>
            report(end).method = method;
            report(end).points = length(j);
            report(end).x_start = r.x(j(1));
            report(end).x_end = r.x(j(end));
            report(end).loglog_slope = slope;
            report(end).end_to_start = growth;
            report(end).queries_start = r.queries(j(1));
            report(end).queries_end = r.queries(j(end));
            report(end).max_uniform_fraction = max(r.uniform_state_error_bound./r.epsilon);
        end
    end
    writetable(struct2table(report),fullfile(folder,'figure_04_summary.csv'));
end
