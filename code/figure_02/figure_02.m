function fig = figure_02()
    % Figure 2. Probe trajectory and endpoint error on the periodic grid.
    script_dir = fileparts(mfilename('fullpath'));

    % 1D advection-diffusion-reaction benchmark for APS.
    N = 8;
    Lx = 2 * pi;
    dx = Lx / N;
    x = (0:N-1).' * dx;

    u0 = exp(1.25 * cos(x - pi / 3)) .* (1 + 0.12 * cos(2 * x + 0.25));
    u0 = u0 / norm(u0);

    [D1, D2] = periodic_difference_matrices(N, dx);

    style = aps_plot_style();
    phase_color = style.phase;
    phase_nonshifted_color = style.nonshifted;
    amp_color = style.amplitude;
    exact_color = style.reference;
    figure_line_width = style.line;
    marker_size = style.marker;
    axes_font_size = style.axes;
    label_font_size = style.label;
    title_font_size = style.title;

    base_segment_M = 5;
    sweep_segment_M = 1:5;
    Nm_shared = 10000;
    Nt_cases = [1, 5];

    regime_specs = [
    struct('label', 'Multiscale', 'c', 0.1, 'nu_base', 0.20, 'mu', 1.0), ...
    struct('label', 'General', 'c', 2, 'nu_base', 0.20, 'mu', 0.75) ...
    ];

    % Compare two Nt regimes for a strongly separated and a more general coefficient set.
    probe_index = find(x >= pi / 2, 1);
    probe_label = sprintf('$u(t,x_\\star),\\ x_\\star=%.2f$', x(probe_index));
    t_plot_end = 2;
    t_plot = linspace(0, t_plot_end, 1000);
    t_samples = linspace(0, t_plot_end, 15);

    regime_results = cell(numel(regime_specs), 1);
    for regime_idx = 1:numel(regime_specs)
        regime_results{regime_idx} = build_figure2_regime_data(regime_specs(regime_idx), D1, D2, u0, probe_index, t_plot, t_samples, t_plot_end, base_segment_M, Nm_shared, Nt_cases, sweep_segment_M);
    end

    %%
    fig = figure('Position', [0, 0, 1000, 600]);
    tiledlayout(numel(regime_specs), 2 * numel(Nt_cases), 'TileSpacing', 'compact', 'Padding', 'compact');

    trajectory_panel_labels = 'abcd';
    trajectory_panel_idx = 1;
    for regime_idx = 1:numel(regime_results)
        regime_result = regime_results{regime_idx};
        for case_idx = 1:numel(regime_result.case_specs)
            case_spec = regime_result.case_specs{case_idx};
            case_data = regime_result.case_data{case_idx};

            nexttile;
            plot(regime_result.t_truth, regime_result.trajectory_values, '-', 'Color', exact_color, 'LineWidth', figure_line_width);
            hold on;
            plot(t_samples, case_data.phase_samples_a, 'LineStyle', 'none', 'Marker', 'o', 'Color', phase_color, ...
            'LineWidth', figure_line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            plot(t_samples, case_data.phase_nonshifted_samples_a, 'LineStyle', 'none', 'Marker', '^', 'Color', phase_nonshifted_color, ...
            'LineWidth', figure_line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            plot(t_samples, case_data.amp_samples_a, 'LineStyle', 'none', 'Marker', 's', 'Color', amp_color, ...
            'LineWidth', figure_line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            hold off;
            box on;
            xlim([min(regime_result.t_truth), max(regime_result.t_truth)]);
            ylim(regime_result.trajectory_ylim);
            xlabel('$t$', 'Interpreter', 'latex', 'FontSize', label_font_size);
            ylabel(probe_label, 'Interpreter', 'latex', 'FontSize', label_font_size);
            title(sprintf('$\\textbf{(%s)}\\; \\textrm{%s},\\ N_t=%d$', trajectory_panel_labels(trajectory_panel_idx), regime_result.label, case_spec.Nt), ...
            'Interpreter', 'latex', 'FontSize', title_font_size);
            ax = gca;
            ax.TickLabelInterpreter = 'latex';
            ax.TickDir = 'out';
            ax.FontSize = axes_font_size;
            pbaspect(ax,[1 1 1]);
            hide_axes_toolbar(ax);
            trajectory_panel_idx = trajectory_panel_idx + 1;

            nexttile;
            h_phase_M = semilogy(case_spec.phase_sweep.M, max(case_data.phase_errors_M, 1e-16), 'o-', 'Color', phase_color, 'LineWidth', figure_line_width, ...
            'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            hold on;
            h_phase_nonshifted_M = semilogy(case_spec.phase_nonshifted_sweep.M * case_spec.phase_nonshifted_sweep.Nt, max(case_data.phase_nonshifted_errors_M, 1e-16), '^-', 'Color', phase_nonshifted_color, 'LineWidth', figure_line_width, ...
            'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            h_amp_M = semilogy(case_spec.amplitude_sweep.M * case_spec.amplitude_sweep.Nt, max(case_data.amplitude_errors_M, 1e-16), 's-', 'Color', amp_color, 'LineWidth', figure_line_width, ...
            'MarkerSize', marker_size, 'MarkerFaceColor', 'none');
            hold off;
            box on;
            xlim([1*Nt_cases(case_idx),5*Nt_cases(case_idx)]);
            ylim(regime_result.truncation_ylim);
            xlabel('Truncation', 'Interpreter', 'latex', 'FontSize', label_font_size);
            ylabel('$\|u_{\mathrm{APS}}-u_{\mathrm{ref}}\|$', 'Interpreter', 'latex', 'FontSize', label_font_size);
            if regime_idx == 1 && case_idx == 1
                legend_axes = gca;
                hold(legend_axes,'on');
                truth_key = plot(legend_axes,NaN,NaN,'-','Color',exact_color,'LineWidth',style.line);
                hold(legend_axes,'off');
                legend_handles = [truth_key,h_phase_M,h_phase_nonshifted_M,h_amp_M];
            end
            ax = gca;
            ax.TickLabelInterpreter = 'latex';
            ax.TickDir = 'out';
            ax.FontSize = axes_font_size;
            pbaspect(ax,[1 1 1]);
            hide_axes_toolbar(ax);
        end
    end

    lg = aps_legend(legend_axes,legend_handles, ...
        {'Ground truth','Phase-driven shifted','Phase-driven non-shifted','Amplitude-driven'});
    lg.Layout.Tile = 'south';
    set(fig,'PaperPositionMode','auto');
    drawnow;
    exportgraphics(fig, fullfile(script_dir,'figure_02.pdf'),'ContentType','vector');
    endpoints = aps_endpoint_controls(regime_results,Nm_shared,2,script_dir);
    samples = aps_trajectory_table(regime_results,t_samples,2,script_dir);
    save(fullfile(script_dir,'figure_02_data.mat'),'regime_results','regime_specs', ...
        't_samples','Nm_shared','Nt_cases','endpoints','samples');

    %%
end

function regime_result = build_figure2_regime_data(regime_spec, D1, D2, u0, probe_index, t_plot, t_samples, t_plot_end, base_segment_M, Nm_shared, Nt_cases, sweep_segment_M)
    state_dim = size(D1, 1);
    A = regime_spec.mu * eye(state_dim) - regime_spec.nu_base * D2 + regime_spec.c * D1;
    A1 = 0.5 * (A + A');
    A2 = (A - A') / (2i);

    [t_truth, truth_traj] = exact_linear_trajectory(t_plot, A, u0);
    trajectory_values = truth_traj(:, probe_index);
    trajectory_padding = 0.1 * max(max(trajectory_values) - min(trajectory_values), 1e-12);
    trajectory_ylim = [min(trajectory_values) - trajectory_padding, max(trajectory_values) + trajectory_padding];

    case_specs = cell(numel(Nt_cases), 1);
    case_data = cell(numel(Nt_cases), 1);
    all_truncation_errors = [];
    for case_idx = 1:numel(Nt_cases)
        case_specs{case_idx} = build_case_spec(base_segment_M, Nm_shared, Nt_cases(case_idx), sweep_segment_M);
        case_data{case_idx} = compute_figure2_case(u0, A, A1, A2, probe_index, t_samples, t_plot_end, case_specs{case_idx});
        all_truncation_errors = [
        all_truncation_errors;
        case_data{case_idx}.phase_errors_M(:);
        case_data{case_idx}.phase_nonshifted_errors_M(:);
        case_data{case_idx}.amplitude_errors_M(:)
        ];
    end
    truncation_ylim = [max(min(all_truncation_errors) / 2, 1e-16), max(all_truncation_errors) * 2];

    regime_result = struct(...
    'label', regime_spec.label, ...
    'A1', A1, 'A2', A2, 'initial_state', u0, 'indices', probe_index, 'components', "probe", ...
    't_truth', t_truth, ...
    'trajectory_values', trajectory_values, ...
    'trajectory_ylim', trajectory_ylim, ...
    'truncation_ylim', truncation_ylim, ...
    'case_specs', {case_specs}, ...
    'case_data', {case_data} ...
    );
end

function case_spec = build_case_spec(base_segment_M, Nm_shared, Nt, sweep_segment_M)
    phase_display = struct('M', base_segment_M * Nt, 'Nm', Nm_shared);
    amplitude_display = struct('M', base_segment_M, 'Nm', Nm_shared, 'Nt', Nt);
    phase_nonshifted_display = struct('M', base_segment_M, 'Nm', Nm_shared, 'Nt', Nt);
    validate_display_truncation_alignment(phase_display, amplitude_display, phase_nonshifted_display);

    phase_sweep = struct('Nm', Nm_shared, 'M', Nt * sweep_segment_M);
    phase_nonshifted_sweep = struct('Nm', Nm_shared, 'Nt', Nt, 'M', sweep_segment_M);
    amplitude_sweep = struct('Nm', Nm_shared, 'Nt', Nt, 'M', sweep_segment_M);
    validate_sweep_truncation_alignment(phase_sweep, amplitude_sweep, phase_nonshifted_sweep);

    case_spec = struct(...
    'Nt', Nt, ...
    'phase_display', phase_display, ...
    'amplitude_display', amplitude_display, ...
    'phase_nonshifted_display', phase_nonshifted_display, ...
    'phase_sweep', phase_sweep, ...
    'phase_nonshifted_sweep', phase_nonshifted_sweep, ...
    'amplitude_sweep', amplitude_sweep ...
    );
end

function case_data = compute_figure2_case(u0, A, A1, A2, probe_index, t_samples, t_error, case_spec)
    u_ref = exact_linear_state(t_error, A, u0);

    phase_samples_a = zeros(size(t_samples));
    phase_nonshifted_samples_a = zeros(size(t_samples));
    amp_samples_a = zeros(size(t_samples));
    for idx = 1:numel(t_samples)
        t_now = t_samples(idx);
        phase_state = phase_driven_state(u0, A1, A2, t_now, case_spec.phase_display);
        phase_nonshifted_state_now = phase_nonshifted_state(u0, A1, A2, t_now, case_spec.phase_nonshifted_display);
        amp_state = amplitude_driven_state(u0, A1, A2, t_now, case_spec.amplitude_display);
        phase_samples_a(idx) = real(phase_state(probe_index));
        phase_nonshifted_samples_a(idx) = real(phase_nonshifted_state_now(probe_index));
        amp_samples_a(idx) = real(amp_state(probe_index));
    end

    phase_errors_M = zeros(size(case_spec.phase_sweep.M));
    for idx = 1:numel(case_spec.phase_sweep.M)
        params = struct('M', case_spec.phase_sweep.M(idx), 'Nm', case_spec.phase_sweep.Nm);
        phase_errors_M(idx) = norm(phase_driven_state(u0, A1, A2, t_error, params) - u_ref);
    end

    phase_nonshifted_errors_M = zeros(size(case_spec.phase_nonshifted_sweep.M));
    for idx = 1:numel(case_spec.phase_nonshifted_sweep.M)
        params = struct('M', case_spec.phase_nonshifted_sweep.M(idx), 'Nm', case_spec.phase_nonshifted_sweep.Nm, 'Nt', case_spec.phase_nonshifted_sweep.Nt);
        phase_nonshifted_errors_M(idx) = norm(phase_nonshifted_state(u0, A1, A2, t_error, params) - u_ref);
    end

    amplitude_errors_M = zeros(size(case_spec.amplitude_sweep.M));
    for idx = 1:numel(case_spec.amplitude_sweep.M)
        params = struct('M', case_spec.amplitude_sweep.M(idx), 'Nm', case_spec.amplitude_sweep.Nm, 'Nt', case_spec.amplitude_sweep.Nt);
        amplitude_errors_M(idx) = norm(amplitude_driven_state(u0, A1, A2, t_error, params) - u_ref);
    end

    case_data = struct(...
    'phase_samples_a', phase_samples_a, ...
    'phase_nonshifted_samples_a', phase_nonshifted_samples_a, ...
    'amp_samples_a', amp_samples_a, ...
    'phase_errors_M', phase_errors_M, ...
    'phase_nonshifted_errors_M', phase_nonshifted_errors_M, ...
    'amplitude_errors_M', amplitude_errors_M ...
    );
end

function state = phase_driven_state(initial_state, A1, A2, t_final, params)
    operator = aps_strict_grid(A1, A2, t_final, params.M, params.Nm, 1, 'shifted');
    state = real(operator * initial_state);
end

function state = phase_nonshifted_state(initial_state, A1, A2, t_final, params)
    operator = aps_strict_grid(A1, A2, t_final, params.M, params.Nm, params.Nt, 'unshifted');
    state = real(operator * initial_state);
end

function state = amplitude_driven_state(initial_state, A1, A2, t_final, params)
    operator = aps_gaussian_segment(A1, A2, t_final, params.M, params.Nm, params.Nt, 8, 100);
    state = real(operator * initial_state);
end

function validate_display_truncation_alignment(phase_display, amplitude_display, phase_nonshifted_display)
    if phase_display.M ~= amplitude_display.M * amplitude_display.Nt
        error('Panel (a) requires phase_display.M = amplitude_display.M * amplitude_display.Nt.');
    end
    if phase_display.M ~= phase_nonshifted_display.M * phase_nonshifted_display.Nt
        error('Panel (a) requires phase_display.M = phase_nonshifted_display.M * phase_nonshifted_display.Nt.');
    end
end

function validate_sweep_truncation_alignment(phase_sweep, amplitude_sweep, phase_nonshifted_sweep)
    if any(phase_sweep.M ~= amplitude_sweep.M * amplitude_sweep.Nt)
        error('Panel (b) requires phase_sweep.M = amplitude_sweep.M * amplitude_sweep.Nt.');
    end
    if any(phase_sweep.M ~= phase_nonshifted_sweep.M * phase_nonshifted_sweep.Nt)
        error('Panel (b) requires phase_sweep.M = phase_nonshifted_sweep.M * phase_nonshifted_sweep.Nt.');
    end
end

function [D1, D2] = periodic_difference_matrices(N, h)
    D1 = zeros(N, N);
    D2 = zeros(N, N);
    for row = 1:N
        row_plus = mod(row, N) + 1;
        row_minus = mod(row - 2, N) + 1;
        D1(row, row_plus) = 1 / (2 * h);
        D1(row, row_minus) = -1 / (2 * h);
        D2(row, row_plus) = 1 / h^2;
        D2(row, row) = -2 / h^2;
        D2(row, row_minus) = 1 / h^2;
    end
end

function [t_out, trajectory] = exact_linear_trajectory(t_grid, A, initial_state)
    t_out = t_grid(:);
    trajectory = zeros(numel(t_out), numel(initial_state));
    for idx = 1:numel(t_out)
        trajectory(idx, :) = real((expm(-A * t_out(idx)) * initial_state).');
    end
end

function state = exact_linear_state(t_final, A, initial_state)
    state = real(expm(-A * t_final) * initial_state);
end

function hide_axes_toolbar(ax)
    if isprop(ax, 'Toolbar') && ~isempty(ax.Toolbar)
        ax.Toolbar.Visible = 'off';
    end
end
