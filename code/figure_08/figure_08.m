function figure_08()
    % Fig. 8: tolerance dependence of the LCHS variants.
    alpha_vals = [1, 2, 4];
    beta = 0.9;
    x = 0:0.05:1;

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

    %% Plotting
    % Omit unresolved quadrature residuals; they do not establish asymptotic rates.
    err1_all(err1_all < 1e-11) = NaN;
    err2_all(err2_all < 1e-11) = NaN;
    err3_all(err3_all < 1e-11) = NaN;
    x_fixed_idx = find(x >= 0.25, 1);
    if isempty(x_fixed_idx)
        x_fixed_idx = round(length(x)/2);
    end

    figure('Position', [0 100 625 500]);
    t = tiledlayout(2, 4, 'TileSpacing', 'loose', 'Padding', 'loose');

    colors1 = [aps_color('#f98031');aps_color('#62bb6d');aps_color('#5ca4d0')];
    colors2 = [aps_color('#c54102');aps_color('#157f3b');aps_color('#1764ab')];

    nexttile([1,2]);
    hold on;
    for idx = 1:length(alpha_vals)
        plot(-log(err1_all(idx,:,x_fixed_idx)), log(M1), 'o-', 'Color', colors1(idx,:), ...
        'LineWidth', 1, 'MarkerSize', 4);
    end
    hold off;
    ylabel('$\log M_1$','Interpreter','latex');
    xlabel('$\log\varepsilon^{-1}$','Interpreter','latex');
    xticks([0, 4, 8, 12]);
    title('$\textbf{(a)}\ \textbf{LCHS}$','Interpreter','latex');
    box on;
    ax = gca;
    ax.TickLabelInterpreter = 'latex';

    nexttile([1,2]);
    hold on;
    for idx = 1:length(alpha_vals)
        color = colors1(idx,:);
        plot(power(-log(err2_all(idx,:,x_fixed_idx)),1/beta), M2,  'o-', 'Color', color, ...
        'LineWidth', 1, 'MarkerSize', 4);
    end
    hold off;
    ylabel('$M_2$','Interpreter','latex');
    xlabel('$(\log\varepsilon^{-1})^{1/\beta}$','Interpreter','latex');
    xticks([0, 5, 10, 15])
    title('$\textbf{(b)}\ \textbf{Improved\ LCHS}$','Interpreter','latex');
    box on;
    ax = gca;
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
        'LineWidth', 1, 'MarkerSize', 4);
    end
    hold off;
    ylabel('$M_3$','Interpreter','latex');
    xlabel('$\log\varepsilon^{-1}$','Interpreter','latex');
    xticks([0, 20, 40])
    title('$\textbf{(c)}\ \textbf{Gaussian\ LCHS}$','Interpreter','latex');
    box on;

    lgd = legend(h, {'$\lambda=1$', '$\lambda=2$', '$\lambda=4$'});
    lgd.Layout.Tile = 'east';
    lgd.Interpreter = 'latex';

    ax = gca;
    ax.TickLabelInterpreter = 'latex';

    set(gcf, 'PaperPositionMode', 'auto');
    exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), 'figure_08.pdf'),'Resolution', 300);
end
