function samples = aps_trajectory_table(regimes,t_samples,number,folder)
% Store raw coordinates and flag off-scale samples without clipping them.
    rows = struct([]);
    panel = 0;
    for r = 1:numel(regimes)
        model = regimes{r};
        y0 = model.initial_state;
        A = model.A1+1i*model.A2;
        limits = model.trajectory_ylim;
        for c = 1:numel(model.case_specs)
            spec = model.case_specs{c};
            raw = model.case_data{c};
            % The single probe is stored as a row, component data as columns.
            phase = reshape(raw.phase_samples_a,numel(t_samples),[]);
            plain = reshape(raw.phase_nonshifted_samples_a,numel(t_samples),[]);
            amp = reshape(raw.amp_samples_a,numel(t_samples),[]);
            assert(size(phase,2)==numel(model.indices));
            panel = panel+1;
            for k = 1:numel(t_samples)
                ref = real(expm(-A*t_samples(k))*y0);
                for j=1:size(phase,2)
                    point = plain(k,j);
                    rows(end+1).panel = string(char('a'+panel-1)); %#ok<AGROW>
                    rows(end).regime = string(model.label);
                    rows(end).Nt = spec.Nt;
                    rows(end).M = spec.amplitude_display.M;
                    rows(end).total_order = spec.phase_display.M;
                    rows(end).time = t_samples(k);
                    rows(end).component = string(model.components(j));
                    rows(end).reference = ref(model.indices(j));
                    rows(end).shifted = phase(k,j);
                    rows(end).unshifted = point;
                    rows(end).amplitude = amp(k,j);
                    rows(end).lower_limit = limits(1);
                    rows(end).upper_limit = limits(2);
                    rows(end).off_scale = (point>limits(2))-(point<limits(1));
                    assert(all([rows(end).shifted,rows(end).amplitude]>=limits(1)));
                    assert(all([rows(end).shifted,rows(end).amplitude]<=limits(2)));
                end
            end
        end
    end
    samples = struct2table(rows);
    writetable(samples,fullfile(folder,sprintf('figure_%02d_samples.csv',number)));
end
