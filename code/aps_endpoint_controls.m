function controls = aps_endpoint_controls(regimes,grid,number,folder)
% Endpoint and matched-grid controls for the original two physical models.
% Each row identifies its actual number of segments, order and time mesh.
    rows = struct([]);
    for r = 1:numel(regimes)
        model = regimes{r};
        t = model.t_truth(end);
        A1 = model.A1; A2 = model.A2; y0 = model.initial_state;
        ref = expm(-(A1+1i*A2)*t)*y0;
        required = 1+floor(norm(A2,2)*t/log(2));
        for c = 1:numel(model.case_specs)
            spec = model.case_specs{c};
            raw = model.case_data{c};
            Nt = spec.Nt;
            orders = spec.amplitude_sweep.M;
            for i = 1:numel(orders)
                M = orders(i);
                global_shift = aps_strict_grid(A1,A2,t,Nt*M,grid,1,'shifted');
                if Nt == 1
                    same_grid = global_shift;
                    split = global_shift;
                else
                    same_grid = aps_strict_grid(A1,A2,t,Nt*M,Nt*grid,1,'shifted');
                    split = aps_strict_grid(A1,A2,t,M,grid,Nt,'shifted');
                end
                direct = aps_strict_grid(A1,A2,t,M,grid,Nt,'unshifted');
                gaussian = aps_gaussian_segment(A1,A2,t,M,grid,Nt,8,100);
                exact_gaps = aps_insertion_reference(A1,A2,t,M,grid,Nt);
                operators = {global_shift,same_grid,split,direct,gaussian,exact_gaps};
                labels = ["global_shift","global_same_grid","segment_shift", ...
                    "unshifted","amplitude","amplitude_exact_gaps"];
                nsegments = [1,1,Nt,Nt,Nt,Nt];
                local_order = [Nt*M,Nt*M,M,M,M,M];
                intervals = [grid,Nt*grid,grid,grid,grid,grid];
                plotted = [raw.phase_errors_M(i),NaN,NaN, ...
                    raw.phase_nonshifted_errors_M(i),raw.amplitude_errors_M(i),NaN];
                for j=1:numel(labels)
                    z = operators{j}*y0;
                    assert(norm(imag(z)) <= 1e-11*max(1,norm(z)));
                    z = real(z);
                    v = real(ref);
                    abs_error = norm(z-v);
                    if ~isnan(plotted(j))
                        assert(abs(abs_error-plotted(j))<1e-12*max(1,abs_error));
                    end
                    assert(norm(z)>0 && norm(v)>0);
                    unit_error = norm(z/norm(z)-v/norm(v));
                    overlap = (v/norm(v))'*(z/norm(z));
                    aligned = norm(z/norm(z)*exp(-1i*angle(overlap))-v/norm(v));
                    rows(end+1).figure = number; %#ok<AGROW>
                    rows(end).regime = string(model.label);
                    rows(end).Nt = Nt;
                    rows(end).order = M;
                    rows(end).time = t;
                    rows(end).method = labels(j);
                    rows(end).actual_segments = nsegments(j);
                    rows(end).local_order = local_order(j);
                    rows(end).mesh_per_segment = intervals(j);
                    rows(end).total_mesh = intervals(j)*nsegments(j);
                    rows(end).total_order = local_order(j)*nsegments(j);
                    rows(end).abs_error = abs_error;
                    rows(end).unit_error = unit_error;
                    rows(end).unit_up_to_phase = aligned;
                    rows(end).output_norm = norm(z);
                    rows(end).reference_norm = norm(v);
                    rows(end).A1max = norm(A1,2);
                    rows(end).A2max = norm(A2,2);
                    rows(end).commutator = norm(A1*A2-A2*A1,2);
                    rows(end).short_segment_minimum = required;
                    rows(end).used_in_plot = ~isnan(plotted(j));
                end
            end
        end
    end
    controls = struct2table(rows);
    file = sprintf('figure_%02d_endpoints.csv',number);
    writetable(controls,fullfile(folder,file));
end
