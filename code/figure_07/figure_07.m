function figure_07()
    % Fig. 7: decay of Fourier coefficients.
    alphas = [0.5, 1, 2, 4, 8];
    eta_max = 20;
    N_eta = 1001;
    tol = 1e-10;

    colors1 = [aps_color('#bc141a');aps_color('#f98031');aps_color('#62bb6d');aps_color('#5ca4d0');aps_color('#9390c3')];
    colors2 = [aps_color('#67030d');aps_color('#c54102');aps_color('#157f3b');aps_color('#1764ab');aps_color('#61409b')];

    figure('Position', [100 100 425 300]);
    hold on;

    plot([0, 5], [-0.85, 5-0.85], '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 1.5);
    plot([0, 5], [1.1, 10+1.1], '--', 'Color', [0.7,0.7,0.7], 'LineWidth', 1.5);

    x_fill = [0, 0, 1.2, 2.3, 2.3,0.85];
    y_fill = [0, 1.1, 3.5, 3.5, 1.45,0];
    fill(x_fill, y_fill, [0.8,0.8,0.8], 'FaceAlpha', 0.3, 'EdgeColor', 'none');

    h_data = gobjects(1, length(alphas));
    h_fit  = gobjects(1, length(alphas));

    min_result = 10000;
    max_result = 0;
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

        max_result=max([x_data,max_result]);
        min_result=min([min(y_data-x_data),min_result]);
        h_data(idx) = plot(x_data, y_data, 'o-', 'MarkerIndices', 1:8:numel(x_data), 'Color', colors1(idx,:), 'LineWidth', 1.5, 'MarkerSize', 6, 'DisplayName', sprintf('$\\alpha = %.1f$', alpha));

        valid_fit = find(isfinite(y_data));
        valid_fit = valid_fit(max(1, end-5):end);
        fit_x_data = x_data(valid_fit);
        fit_y_data = y_data(valid_fit);
        p = polyfit(fit_x_data, fit_y_data, 1);
        plot_x_data = 0 : 0.1 : max(fit_x_data);
        plot_y_fit = polyval(p, plot_x_data);
        plot_x_data = plot_x_data(plot_y_fit>0);
        plot_y_fit = plot_y_fit(plot_y_fit>0);
        if(idx<=3)
            h_fit(idx) = plot(plot_x_data, plot_y_fit, '--', 'Color', colors2(idx,:), 'LineWidth', 1.5);
        end
    end

    xlabel('$\log\eta$', 'Interpreter', 'latex', 'FontSize', 12);
    ylabel('$\log\log|\gamma(\eta)|^{-1}$', 'Interpreter', 'latex', 'FontSize', 12);
    box on;
    ax = gca;
    ax.TickLabelInterpreter = 'latex';
    ax.FontSize = 10;
    xlim([0,2.3]);
    ylim([0,3.5]);

    text(0.25, 2.75, '$\textrm{Slope}=2$', ...
    'Interpreter', 'latex', 'FontSize', 6, 'Color', [0.4,0.4,0.4]);
    text(1.5, 0.5, '$\textrm{Slope}=1$', ...
    'Interpreter', 'latex', 'FontSize', 6, 'Color', [0.4,0.4,0.4]);

    legend(h_data(h_data~=0), 'Location', 'eastoutside', 'Interpreter', 'latex');

    set(gcf, 'PaperPositionMode', 'auto');
    exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), 'figure_07.pdf'), 'Resolution', 300);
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

