function fig = figure_08()
    % Fig. 8: tolerance dependence of the LCHS variants.
    folder = fileparts(mfilename('fullpath'));
    style = aps_plot_style();
    alpha_vals = [1, 2, 4];
    beta = 0.9;
    x = 0.25; % Fixed scalar evaluation point in all panels.

    M1 = linspace(1, 100, 51);
    M2 = linspace(1, 100, 51);
    M3 = linspace(1, 100, 51);

    err1_all = zeros(length(alpha_vals), length(M1), length(x));
    err2_all = zeros(length(alpha_vals), length(M2), length(x));
    err3_all = zeros(length(alpha_vals), length(M3), length(x));

    for idx_alpha = 1:length(alpha_vals)
        alpha = alpha_vals(idx_alpha);

        for ix = 1:length(x)
            xi = x(ix);
            y_true = exp(-alpha * xi);

            for i = 1:length(M1)
                M = M1(i);
                fun = @(k) exp(-1i * k * xi) ./ (1 + k.^2 / alpha^2) / alpha;
                I = integral(fun, -M, M, 'RelTol', 1e-13, 'AbsTol', 1e-13);
                approx = (1 / pi) * real(I);
                err1_all(idx_alpha, i, ix) = abs(y_true - approx);
            end

            c_beta = exp(-2^beta);
            for i = 1:length(M2)
                M = M2(i);
                fun = @(k) (1 ./ (1 - 1i * k / alpha)) ./ ...
                (2 * pi * c_beta .* exp((1 + 1i * k / alpha).^beta)) ...
                .* exp(-1i * k * xi) / alpha;
                I = integral(fun, -M, M, 'RelTol', 1e-13, 'AbsTol', 1e-13);
                approx = real(I);
                err2_all(idx_alpha, i, ix) = abs(y_true - approx);
            end

            c = 1;
            epsilon = 1e-12; % Resolved finite-kernel approximation target.
            gamma = 1/c*sqrt(c+log((1+1/(2*pi))/epsilon));
            for i = 1:length(M3)
                M = M3(i);
                fun = @(k) exp(c*(1 - 1j * k / alpha)) .* exp(-(k.^2 / alpha^2 + 1)/(4*gamma^2)) ./ (1 + k.^2 / alpha^2) ...
                .* exp(-1i * k * xi) / (alpha * pi);
                I = integral(fun, -M, M, 'RelTol', 1e-13, 'AbsTol', 1e-13);
                approx = real(I);
                err3_all(idx_alpha, i, ix) = abs(y_true - approx);
            end
        end
    end

    % Save residuals before applying the display threshold. Each scaled
    % cutoff M corresponds to an unscaled frequency cutoff M/lambda.
    values = table();
    for j = 1:numel(alpha_vals)
        one = ones(numel(M1),1);
        frame = table(alpha_vals(j)*one,x*one,M1(:),M1(:)/alpha_vals(j), ...
            err1_all(j,:,1)',err2_all(j,:,1)',err3_all(j,:,1)', ...
            beta*one,c*one,epsilon*one,gamma*one, ...
            'VariableNames',{'lambda','t','M','eta_max','original','improved', ...
            'gaussian','beta','c','kernel_target','gamma_width'});
        values = [values;frame]; %#ok<AGROW>
    end
    writetable(values,fullfile(folder,'figure_08_data.csv'));

    %% Plotting
    % Omit unresolved quadrature residuals; they do not establish asymptotic rates.
    err1_all(err1_all < 1e-11) = NaN;
    err2_all(err2_all < 1e-11) = NaN;
    err3_all(err3_all < 1e-11) = NaN;
    x_fixed_idx = 1;
    fig = figure('Units','points','Position',[100 100 456 372]);
    tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

    colors1 = [aps_color('#f98031');aps_color('#62bb6d');aps_color('#5ca4d0')];
    colors2 = [aps_color('#c54102');aps_color('#157f3b');aps_color('#1764ab')];

    nexttile([1,2]);
    hold on;
    for idx = 1:length(alpha_vals)
        plot(-log(err1_all(idx,:,x_fixed_idx)), log(M1), 'o-', 'Color', colors1(idx,:), ...
        'LineWidth', style.line, 'MarkerSize', style.marker-1);
    end
    hold off;
    ylabel('$\log M_1$','Interpreter','latex','FontSize',style.label);
    xlabel('$\log\varepsilon^{-1}$','Interpreter','latex','FontSize',style.label);
    xticks([0, 4, 8, 12]);
    title('$\textbf{(a)}\ \textbf{LCHS}$','Interpreter','latex','FontSize',style.label);
    box on;
    ax = gca;
    pbaspect(ax,[1 1 1]);
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    ax.FontSize = style.axes;
    ax.TickLabelInterpreter = 'latex';

    nexttile([1,2]);
    hold on;
    for idx = 1:length(alpha_vals)
        color = colors1(idx,:);
        plot(power(-log(err2_all(idx,:,x_fixed_idx)),1/beta), M2,  'o-', 'Color', color, ...
        'LineWidth', style.line, 'MarkerSize', style.marker-1);
    end
    hold off;
    ylabel('$M_2$','Interpreter','latex','FontSize',style.label);
    xlabel('$(\log\varepsilon^{-1})^{1/\beta}$','Interpreter','latex','FontSize',style.label);
    xticks([0, 5, 10, 15])
    title('$\textbf{(b)}\ \textbf{Improved\ LCHS}$','Interpreter','latex','FontSize',style.label);
    box on;
    ax = gca;
    pbaspect(ax,[1 1 1]);
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    ax.FontSize = style.axes;
    ax.TickLabelInterpreter = 'latex';

    nexttile(6,[1,2]);
    hold on;
    h = gobjects(1, length(alpha_vals));
    for idx = 1:length(alpha_vals)
        color = colors2(idx,:);
        plot(M3/(alpha_vals(idx)*3), M3, '--', 'Color', color, 'LineWidth', 2);
    end
    for idx = 1:length(alpha_vals)
        color = colors1(idx,:);
        h(idx) = plot(-log(err3_all(idx,:,x_fixed_idx)), M3, 'o-', 'Color', color, ...
        'LineWidth', style.line, 'MarkerSize', style.marker-1);
    end
    hold off;
    ylabel('$M_3$','Interpreter','latex','FontSize',style.label);
    xlabel('$\log\varepsilon^{-1}$','Interpreter','latex','FontSize',style.label);
    xticks([0, 20, 40])
    title('$\textbf{(c)}\ \textbf{Gaussian\ LCHS}$','Interpreter','latex','FontSize',style.label);
    box on;

    lgd = aps_legend(gca,h, {'$\lambda=1$', '$\lambda=2$', '$\lambda=4$'});
    lgd.Layout.Tile = 'east';
    lgd.Interpreter = 'latex';

    ax = gca;
    pbaspect(ax,[1 1 1]);
    if isprop(ax,'Toolbar') && ~isempty(ax.Toolbar), ax.Toolbar.Visible='off'; end
    ax.FontSize = style.axes;
    ax.TickLabelInterpreter = 'latex';

    drawnow;
    exportgraphics(fig,fullfile(folder,'figure_08.pdf'),'ContentType','vector');
end
