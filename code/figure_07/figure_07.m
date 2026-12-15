function fig = figure_07()
    % Fig. 7: decay of Fourier coefficients.
    folder = fileparts(mfilename('fullpath'));
    style = aps_plot_style();
    data = table();
    alphas = [0.5, 1, 2, 4, 8];
    eta_max = 20;
    N_eta = 1001;
    tol = 1e-10;

    colors1 = [aps_color('#bc141a');aps_color('#f98031');aps_color('#62bb6d');aps_color('#5ca4d0');aps_color('#9390c3')];

    fig = figure('Units','points','Position',[100 100 305 220]);
    layout = tiledlayout(fig,1,1,'TileSpacing','compact','Padding','compact');
    ax = nexttile(layout);
    hold on;

    plot([0, 5], [-0.85, 5-0.85], '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 1.5);
    plot([0, 5], [1.1, 10+1.1], '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 1.5);

    x_fill = [0, 0, 1.2, 2.3, 2.3,0.85];
    y_fill = [0, 1.1, 3.5, 3.5, 1.45,0];
    band = fill(x_fill, y_fill, [0.93,0.93,0.93], 'FaceAlpha', 1.0, 'EdgeColor', 'none');

    uistack(band,'bottom');
    h_data = gobjects(1, length(alphas));

    for idx = 1:length(alphas)
        alpha = alphas(idx);

        [eta, gamma] = fourier_transform_robust(alpha, eta_max, N_eta, tol);

        idx_sel = eta > 1 & eta < 10;
        plot_eta = eta(idx_sel);
        plot_gamma = gamma(idx_sel);

        x_data = log(plot_eta);
        y_data = log(-log(abs(plot_gamma)));
        unresolved = abs(plot_gamma) < 1e-11 & alpha ~= 1 & alpha ~= 2;
        sign_change = [false, diff(sign(plot_gamma)) ~= 0];
        y_data(unresolved | sign_change) = NaN;

        h_data(idx) = plot(x_data, y_data, 'o-', 'MarkerIndices', 1:8:numel(x_data), 'Color', colors1(idx,:), 'LineWidth', style.line, 'MarkerSize', style.marker-1, 'DisplayName', sprintf('$\\alpha = %.1f$', alpha));

        % Keep signed coefficients, the display mask, and the line breaks.
        selected = idx_sel(:);
        sign_gap = false(size(selected));
        sign_gap(selected) = sign_change(:);
        below_resolution = false(size(selected));
        below_resolution(selected) = unresolved(:);
        loglog_magnitude = NaN(size(selected));
        loglog_magnitude(selected) = y_data(:);
        frame = table(repmat(alpha,numel(eta),1),eta(:),gamma(:),selected, ...
            sign_gap,below_resolution,loglog_magnitude, ...
            'VariableNames',{'alpha','eta','gamma','selected','sign_gap', ...
            'below_resolution','display_loglog'});
        data = [data;frame]; %#ok<AGROW>
    end

    xlabel('$\log\eta$', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('$\log\log|\gamma(\eta)|^{-1}$', 'Interpreter', 'latex', 'FontSize', 12);
    box on;
    pbaspect(ax,[1 1 1]);
    ax.TickLabelInterpreter = 'latex';
    ax.FontSize = 10;
    xlim([0,2.3]);
    ylim([0,3.5]);

    text(0.10, 3.05, '$\textrm{Slope}\ 2$', ...
    'Interpreter', 'latex', 'FontSize', style.axes-1, 'Color', [0.4,0.4,0.4]);
    text(1.40, 0.26, '$\textrm{Slope}\ 1$', ...
    'Interpreter', 'latex', 'FontSize', style.axes-1, 'Color', [0.4,0.4,0.4]);

    labels = arrayfun(@(a) sprintf('$\\alpha=%g$',a),alphas,'UniformOutput',false);
    lg = aps_legend(ax,h_data,labels);
    lg.Layout.Tile = 'east';
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    writetable(data,fullfile(folder,'figure_07_data.csv'));
    drawnow;
    exportgraphics(fig,fullfile(folder,'figure_07.pdf'),'ContentType','vector');
end

function [eta, gamma_direct] = fourier_transform_robust(alpha, eta_max, N_eta, tol)
    eta = linspace(-eta_max, eta_max, N_eta);
    gamma_direct = zeros(size(eta));

    for i = 1:length(eta)
        if alpha == 1
            gamma_direct(i) = 1/(pi*(1+eta(i)^2));
            continue;
        elseif alpha == 2
            gamma_direct(i) = exp(-eta(i)^2/4)/(2*sqrt(pi));
            continue;
        elseif eta(i) == 0
            integrand = @(x) exp(-x.^alpha);
            gamma_direct(i) = (1/pi) * integral(integrand, 0, Inf, 'RelTol', tol, 'AbsTol', tol/100);
        else
            integrand = @(x) exp(-x.^alpha) .* cos(eta(i) * x);
            gamma_direct(i) = (1/pi) * integral(integrand, 0, Inf, 'RelTol', tol, 'AbsTol', tol/100);
        end
    end
end

