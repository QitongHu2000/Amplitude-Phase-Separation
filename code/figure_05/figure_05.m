function figure_05()
    % Earlier MATLAB drawing of the Fig. 5 comparison; main.tex draws this figure with TikZ.
    figure('Position', [100, 100, 1000, 400]);
    hold on;
    axis equal;
    box off;
    axis off;

    xticks([]);
    yticks([]);
    xlim([-3,3]);
    ylim([-1.2,1.2]);

    text(-2.2, 0.5, '\textbf{Time-Independent}', 'Interpreter', 'latex','FontSize',10,'FontWeight','bold');
    text(-2.2, -0.5, '\textbf{Time-Dependent}', 'Interpreter', 'latex','FontSize',10,'FontWeight','bold');
    text(-0.75, 1, '\textbf{Unitary Operator}', 'Interpreter', 'latex','FontSize',10,'FontWeight','bold');
    text(0.9, 1, '\textbf{Hermitian Operator}', 'Interpreter', 'latex','FontSize',10,'FontWeight','bold');

    rectangle('Position', [-0.54, 0.3, 0.85, 0.4], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.9765, 0.5020, 0.1922], ...
    'EdgeColor', [0.7725, 0.2549, 0.0078], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.5)
    text(-0.465, 0.5, 'Optimality', 'Interpreter', 'latex','FontSize',10);

    rectangle('Position', [1.025, 0.3, 1.14, 0.4], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.9765, 0.5020, 0.1922], ...
    'EdgeColor', [0.7725, 0.2549, 0.0078], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.5)
    text(1.215, 0.575, 'Square-Root', 'Interpreter', 'latex','FontSize',10);
    text(1.1, 0.425, 'Fast-Forwarding', 'Interpreter', 'latex','FontSize',10);

    rectangle('Position', [-0.73, -0.7, 1.255, 0.4], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.3608, 0.6431, 0.8157], ...
    'EdgeColor', [0.0902, 0.3922, 0.6706], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.5)
    text(-0.65, -0.515, 'Nearly-Optimality', 'Interpreter', 'latex','FontSize',10);

    rectangle('Position', [0.95, -0.7, 1.35, 0.4], ...
    'Curvature', [0.1/1, 0.1/0.5], ...
    'FaceColor', [0.3608, 0.6431, 0.8157], ...
    'EdgeColor', [0.0902, 0.3922, 0.6706], ...
    'LineWidth', 1, ...
    'FaceAlpha', 0.5)
    text(1.1, -0.44, 'Non-Square-Root', 'Interpreter', 'latex','FontSize',10);
    text(1.125, -0.59, 'Fast-Forwarding', 'Interpreter', 'latex','FontSize',10);

    text(1.05, -0.025, 'Phase', 'Interpreter', 'latex','FontSize',10,'color','r','Rotation',-19)
    text(-0.1, -0.175, 'Amplitude', 'Interpreter', 'latex','FontSize',10,'color','r','Rotation',19)

    myannotation1([1.325,-0.015],[0.27,-0.2]);
    myannotation1([-0.01,1.325],[0.27,-0.2]);
    myannotation2([0.35,0.9],[0.425,0.425]);
    %text(0.6, 0.6, '?', 'Interpreter', 'latex','FontSize',10,'color','r')

    hold off;

    set(gcf, 'PaperPositionMode', 'auto');
    exportgraphics(gcf, fullfile(fileparts(mfilename('fullpath')), 'figure_05.pdf'),'Resolution', 300);

end

function [] = myannotation1(xdots,ydots)
    x_lim = xlim;
    y_lim = ylim;
    norm_x_start = (xdots(1) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_start = (ydots(1) - y_lim(1)) / (y_lim(2) - y_lim(1));
    norm_x_end = (xdots(2) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_end = (ydots(2) - y_lim(1)) / (y_lim(2) - y_lim(1));
    annotation('line',[norm_x_start,norm_x_end], [norm_y_start,norm_y_end],'LineWidth',1,'Color',[0.5,0.5,0.5]);
    %annotation('arrow',[norm_x_end,norm_x_start], [norm_y_end,norm_y_start],'LineWidth',1);
end

function [] = myannotation2(xdots,ydots)
    x_lim = xlim;
    y_lim = ylim;
    norm_x_start = (xdots(1) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_start = (ydots(1) - y_lim(1)) / (y_lim(2) - y_lim(1));
    norm_x_end = (xdots(2) - x_lim(1)) / (x_lim(2) - x_lim(1));
    norm_y_end = (ydots(2) - y_lim(1)) / (y_lim(2) - y_lim(1));
    annotation('line',[norm_x_start,norm_x_end], [norm_y_start,norm_y_end],'LineStyle','--','LineWidth',1,'Color',[0.5,0.5,0.5]);
    %annotation('arrow',[norm_x_end,norm_x_start], [norm_y_end,norm_y_start],'LineWidth',1);
end
