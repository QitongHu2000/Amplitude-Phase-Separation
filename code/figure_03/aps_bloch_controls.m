function controls = aps_bloch_controls(model,Nm,folder)
% Isolate truncation, time-grid and Gaussian errors at the same endpoint.
% A short segment alone is not a certificate for the other error sources.
    A1 = model.A1; A2 = model.A2; y0 = model.initial_state;
    t = model.t_truth(end);
    ref = real(expm(-(A1+1i*A2)*t)*y0);
    required = 1+floor(norm(A2,2)*t/log(2));
    rows = struct([]);
    for Nt = unique([1 5 required],'stable')
        for M = 1:5
            [discrete,continuous] = aps_insertion_reference(A1,A2,t,M,Nm,Nt);
            grid = real(discrete*y0);
            series = real(continuous*y0);
            for rule = [8 100;12 256]'
                R = rule(1); NA = rule(2);
                out = aps_gaussian_segment(A1,A2,t,M,Nm,Nt,R,NA)*y0;
                assert(norm(imag(out))<1e-12);
                z = real(out);
                assert(norm(z)>0 && norm(grid)>0 && norm(series)>0);
                rows(end+1).Nt = Nt; %#ok<AGROW>
                rows(end).M = M;
                rows(end).Nm = Nm;
                rows(end).R = R;
                rows(end).NA = NA;
                rows(end).passes_short_segment = Nt>=required;
                rows(end).reference_norm = norm(ref);
                rows(end).output_norm = norm(z);
                rows(end).abs_error = norm(z-ref);
                rows(end).unit_error = direction(z,ref);
                rows(end).series_abs_error = norm(series-ref);
                rows(end).series_unit_error = direction(series,ref);
                rows(end).exact_gaps_abs_error = norm(grid-ref);
                rows(end).exact_gaps_unit_error = direction(grid,ref);
                % Norms of consecutive differences are not additive.
                rows(end).time_grid_change = norm(grid-series);
                rows(end).gaussian_change = norm(z-grid);
                rows(end).mx = z(1);
                rows(end).my = z(2);
                rows(end).mz = z(3);
            end
        end
    end
    controls = struct2table(rows);
    writetable(controls,fullfile(folder,'figure_03_gaussian.csv'));
end

function d = direction(y,ref)
    d = norm(y/norm(y)-ref/norm(ref));
end
