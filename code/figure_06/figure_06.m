function figure_06()
    % Fig. 6: shifted Dyson truncation scaling.
    alpha_vals = [1, 2, 4];
    x          = 0:0.05:1;

    M1 = 0:2:50;

    err1_all = zeros(length(alpha_vals), length(M1), length(x));
    for idx_alpha = 1:length(alpha_vals)
        alpha = alpha_vals(idx_alpha);

        for ix = 1:length(x)
            xi = x(ix);

            y_true = exp(-alpha * xi);

            for i = 1:length(M1)
                M = M1(i);
                s = 0;
                k = M + 1;
                term = (alpha * (1 - xi))^k / factorial(k);
                for k = M+1:200
                    s = s + term;
                    term = term .* (alpha * (1 - xi)) / (k + 1);
                end
                approx = exp(-alpha) * s;
                err1_all(idx_alpha, i, ix) = abs(approx);
            end
        end
    end

    x_fixed_idx = find(x >= 0.25, 1);
    if isempty(x_fixed_idx)
        x_fixed_idx = round(length(x)/2);
    end

    figure('Position', [100 100 400 300]);
    t = tiledlayout(1, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

    colors1 = [aps_color('#f98031');aps_color('#62bb6d');aps_color('#5ca4d0')];
    colors2 = [aps_color('#c54102');aps_color('#157f3b');aps_color('#1764ab')];

    nexttile;
    hold on;

    plot([0,4.5797], [1.6358,3.9256], '--', 'Color', aps_color('#AAAAAA'), 'LineWidth', 1.5);
    plot([1.2069,5.0989], [0,3.8920], '--', 'Color', aps_color('#AAAAAA'), 'LineWidth', 1.5);

    x = [0, 0, 4.5797, 5, 5.0989, 1.2069];
    y = [0, 1.6358, 3.9256, 4, 3.8920, 0];

    fill(x, y, 'b', 'FaceAlpha', 0.3, 'EdgeColor', aps_color('#AAAAAA'), 'FaceColor', aps_color('#AAAAAA'),'LineStyle','none');

    h = gobjects(1, length(alpha_vals));
    for idx = 1:length(alpha_vals)
        x_data = log(-log(squeeze(err1_all(idx,:,x_fixed_idx))));
        y_data = log(M1);

        x_data = x_data(2:end);
        y_data = y_data(2:end);

        h(idx) = plot(x_data, y_data, 'o-', 'Color', colors1(idx,:), 'LineWidth', 1.5, 'MarkerSize', 6);
        hold on;

        p = polyfit(x_data, y_data, 1);
        y_fit = polyval(p, x_data);

        plot(x_data, y_fit, '--', 'Color', colors2(idx,:), 'LineWidth', 1.5);
    end

    hold off;
    ylabel('$\log M$','Interpreter','latex');
    xlabel('$\log\log\varepsilon^{-1}$','Interpreter','latex');
    xlim([0,5]);
    xticks([0, 2, 4, 6]);
    yticks([0, 1, 2, 3, 4]);
    box on;
    ax = gca;
    ax.TickLabelInterpreter = 'latex';

    text(1, 3, '$\textrm{Slope}=\frac{1}{2}$', 'Interpreter', 'latex','FontSize',6,'color',[0.5,0.5,0.5]);
    text(3, 1.5, '$\textrm{Slope}=1$', 'Interpreter', 'latex','FontSize',6,'color',[0.5,0.5,0.5]);

    lgd = legend(h, {'$\lambda=1$', '$\lambda=2$', '$\lambda=4$'});
    lgd.Layout.Tile = 'east';
    lgd.Interpreter = 'latex';

    set(gcf, 'PaperPositionMode', 'auto');
    exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), 'figure_06.pdf'),'Resolution', 300);
end
