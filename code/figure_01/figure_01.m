function fig = figure_01()
    % Original Figure 1 layout; active MATLAB source for the final manuscript.
    t = linspace(0, 10*pi, 1000);
    u0 = 1;
    u = u0 * exp(-(0.1 + 1i) * t);

    fig = figure('Position', [100, 100, 1000, 400]);
    plot(real(u), imag(u), 'Color', [0.5 0.5 0.5], 'LineStyle', '-', 'LineWidth', 1);
    hold on;
    axis equal;
    box off;
    axis off;

    p1 = [0.9450, -0.2413];
    p2 = [0.6788, -0.6324];

    theta1 = atan2(p1(2), p1(1));
    theta2 = atan2(p2(2), p2(1));

    if theta1 < theta2
        [theta1, theta2] = deal(theta2, theta1);
        [p1, p2] = deal(p2, p1);
    end

    theta_fill = linspace(theta2, theta1, 200);
    arc_x_fill = exp(-0.1*abs(theta_fill)) .* cos(theta_fill);
    arc_y_fill = exp(-0.1*abs(theta_fill)) .* sin(theta_fill);

    plot([0, p1(1)], [0, p1(2)], 'k--', 'LineWidth', 1.5);
    plot([0, p2(1)], [0, p2(2)], 'k--', 'LineWidth', 1.5);

    fill_x = [0, p2(1), arc_x_fill, p1(1), 0];
    fill_y = [0, p2(2), arc_y_fill, p1(2), 0];

    fill(fill_x, fill_y, [0, 0.6, 0],'FaceAlpha', 0.25,'EdgeColor', 'none');

    %xlabel('$\mathrm{Re}[u(t)]$', 'Interpreter', 'latex','FontSize',15);
    %ylabel('$\mathrm{Im}[u(t)]$', 'Interpreter', 'latex','FontSize',15);
    xticks([]);
    yticks([]);
    xlim([-3,3]);
    ylim([-1.2,1.2]);

    plot(real(u), imag(u), 'Color', '#5ca4d0', 'LineStyle', '-', 'LineWidth', 1);

    plot(real(u(1)), imag(u(1)), 'o','color','#1764ab', 'MarkerSize', 12, 'MarkerFaceColor', '#1764ab');
    %plot(real(u(end)), imag(u(end)), 'o','color','#1764ab', 'MarkerSize', 12, 'MarkerFaceColor', '#1764ab');

    plot(p1(1),p1(2), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');
    plot(p2(1),p2(2), 'ko', 'MarkerSize', 3, 'MarkerFaceColor', 'k');

    myannotation2([-0.5,-0.5],[-0.75,-0.33]);
    myannotation2([-0.5,-0.1],[-0.75,-0.75]);

    myannotation3([0.35,0.349],[-0.615,-0.6154]);
    myannotation3([0.411,0.41],[-0.1948,-0.196]);

    text(-0.675, -1.15, '$\mathrm{Re}[u(t)]$', 'Interpreter', 'latex','FontSize',8,'color',[0.5,0.5,0.5]);
    text(-0.95, -0.9, '$\mathrm{Im}[u(t)]$', 'Interpreter', 'latex','FontSize',8, 'Rotation', 90,'color',[0.5,0.5,0.5])
    %text(0, -0.95, 'Direction of $t$', 'Interpreter', 'latex','FontSize',8)

    rectangle('Position', [-2.7, -0.425, 1.6, 0.8], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.8 0.8 0.8], ...
    'EdgeColor', [0.4 0.4 0.4], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.7)
    text(-2.6, 0.125, 'Non-Unitary Dynamics', 'Interpreter', 'latex','FontSize',10);
    text(-2.45, -0.175, '$\frac{\mathrm{d}u(t)}{\mathrm{d}t}=-A(t)u(t)$', 'Interpreter', 'latex','FontSize',10);

    rectangle('Position', [1.3, 0.4, 1.465, 0.5], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.8 0.8 0.8], ...
    'EdgeColor', [0.4 0.4 0.4], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.7)
    text(2.0325, 0.65, 'Hermitian Generator', 'HorizontalAlignment','center', 'Interpreter', 'latex','FontSize',10);

    rectangle('Position', [1.3, -0.9, 1.265, 0.5], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.8 0.8 0.8], ...
    'EdgeColor', [0.4 0.4 0.4], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.7)
    text(1.9325, -0.65, 'Unitary Phase','HorizontalAlignment','center', 'Interpreter', 'latex','FontSize',10);

    myannotation1([-0.75,-0.5],[0,0]);
    myannotation1([0.4515,1.025],[-0.15,-0.475]);
    myannotation1([0.62,1.025],[-0.1,0.53]);

    text(0.615, -0.45, 'Phase', 'Interpreter', 'latex','FontSize',10, 'Rotation', -29.5,'color','r')
    text(0.65, -0.02, 'Amplitude', 'Interpreter', 'latex','FontSize',10, 'Rotation', 56,'color','r')

    hold off;

    set(gcf, 'PaperPositionMode', 'auto');
    exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), 'figure_01.pdf'),'ContentType','vector');

end

function [] = myannotation1(xdots,ydots)
    x_lim = xlim;
    y_lim = ylim;
    norm_x_start = (xdots(1) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_start = (ydots(1) - y_lim(1)) / (y_lim(2) - y_lim(1));
    norm_x_end = (xdots(2) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_end = (ydots(2) - y_lim(1)) / (y_lim(2) - y_lim(1));
    annotation('arrow',[norm_x_start,norm_x_end], [norm_y_start,norm_y_end],'LineWidth',1);
end

function [] = myannotation2(xdots,ydots)
    x_lim = xlim;
    y_lim = ylim;
    norm_x_start = (xdots(1) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_start = (ydots(1) - y_lim(1)) / (y_lim(2) - y_lim(1));
    norm_x_end = (xdots(2) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_end = (ydots(2) - y_lim(1)) / (y_lim(2) - y_lim(1));
    annotation('arrow',[norm_x_start,norm_x_end], [norm_y_start,norm_y_end],'LineWidth',1, 'Color', [0.5 0.5 0.5]);
end

function [] = myannotation3(xdots,ydots)
    x_lim = xlim;
    y_lim = ylim;
    norm_x_start = (xdots(1) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_start = (ydots(1) - y_lim(1)) / (y_lim(2) - y_lim(1));
    norm_x_end = (xdots(2) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_end = (ydots(2) - y_lim(1)) / (y_lim(2) - y_lim(1));
    annotation('arrow',[norm_x_start,norm_x_end], [norm_y_start,norm_y_end],'LineWidth',1, 'Color', '#5ca4d0');
end
