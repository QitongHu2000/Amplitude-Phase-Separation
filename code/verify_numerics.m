function verify_numerics(include_appendices)
% Validate the exported data without regenerating any plots.
% verify_numerics(false) requires only the files for Figures 2 through 4.
    if nargin==0, include_appendices=true; end
    root = fileparts(mfilename('fullpath'));
    file = @(n,kind) fullfile(root,sprintf('figure_%02d',n),sprintf('figure_%02d_%s',n,kind));
    nrows = [120,96];
    for n = 2:3
        a = readtable(file(n,'endpoints.csv'),'TextType','string');
        assert(height(a)==nrows(n-1) && all(a.total_order==a.Nt.*a.order));
        assert(sum(a.used_in_plot)==height(a)/2);
        assert(all(a.total_mesh==a.actual_segments.*a.mesh_per_segment));
        assert(all(a.reference_norm>0 & a.output_norm>0 & a.unit_error<=2+1e-12));
        assert(all(a.unit_up_to_phase<=a.unit_error+1e-11));
        assert(all(a.total_mesh(a.method=="global_shift")==10000));
        assert(all(a.total_mesh(a.method~="global_shift" & a.Nt==5)==50000));
        if n==2
            b = a(a.Nt==5 & a.order==4 & a.regime=="General",:);
            v = b.abs_error(b.method=="unshifted");
            assert(b.abs_error(b.method=="global_same_grid")<v && v<b.abs_error(b.method=="global_shift"));
        else
            b = a(a.Nt==1 & a.order==1 & a.regime=="Multiscale" & a.method=="global_shift",:);
            assert(abs(b.unit_error-0.5784195)<2e-6);
        end
        b = readtable(file(n,'samples.csv'),'TextType','string');
        assert(height(b)==60*(n-1));
        assert(all(b.off_scale==double(b.unshifted>b.upper_limit)-double(b.unshifted<b.lower_limit)));
        counts = arrayfun(@(k) nnz(b.off_scale(b.panel==string(char(96+k)))),1:4);
        if n==2, assert(all(counts==0)); else, assert(isequal(counts,[26 18 14 0])); end
    end
    a = readtable(file(3,'gaussian.csv'));
    assert(height(a)==30 && all(logical(a.passes_short_segment)==(a.Nt==9)));
    k = a.M==4;
    assert(max(abs(a.reference_norm/5.117019905e-10-1))<1e-8);
    assert(abs(a.unit_error(k & a.Nt==1 & a.NA==100)-1.903950)<1e-5);
    assert(abs(a.unit_error(k & a.Nt==1 & a.NA==256)-0.081793)<1e-5);
    assert(all(abs(a.unit_error(k & a.Nt==5)-0.001214)<2e-6));
    file4 = file(4,'data.csv');
    options = detectImportOptions(file4,'TextType','string');
    options = setvartype(options,{'NA','sweep','method'},'string');
    a = readtable(file4,options);
    mat = load(file(4,'data.mat'),'data');
    assert(height(a)==194 && height(mat.data)==194);
    assert(all(a.NA==compose('%.0f',mat.data.NA)));
    used = a.NA_bits>0;
    assert(sum(used)==119 && max(a.NA_bits)==75 && all(2.^a.NA_bits(used)==mat.data.NA(used)));
    assert(all(a.queries==a.sqrtA1_queries+a.A2_queries & a.queries==mat.data.queries));
    assert(all(a.norm_ratio<=a.ratio_bound & a.ratio_bound==4));
    assert(all(a.state_error_bound<=a.epsilon & a.uniform_state_error_bound<=a.epsilon));
    assert(all(a.core_error<=a.epsilon) && max(a.uniform_state_error_bound./a.epsilon)<0.53240);
    assert(all(abs(a.commutator-abs(1./a.T2-1./a.T1).*hypot(a.Omega_x,a.Omega_y))<2e-9));
    for entry = {["time","-2.4","-2","-1.7","-1"], ["dissipation","2.9","3"]}
        v = entry{1};
        for x = str2double(v(2:end))
            k = a.method=="Phase-driven" & a.sweep==v(1) & abs(log10(a.x)-x)<1e-9;
            assert(nnz(k)==1 && a.first_core_M(k)==1 && a.M(k)==6);
        end
    end
    s = readtable(file(4,'summary.csv'),'TextType','string');
    assert(height(s)==8);
    for j=1:height(s)
        b = a(a.sweep==s.sweep(j) & a.method==s.method(j),:);
        if s.sweep(j)=="precision"
            assert(abs(b.queries(end)/b.queries(1)/s.end_to_start(j)-1)<1e-11);
        else
            p=polyfit(log(b.x(end-10:end)),log(b.queries(end-10:end)),1);
            assert(abs(p(1)-s.loglog_slope(j))<1e-10);
        end
    end
    fprintf('Passed: 216 endpoint records, 180 samples, 30 Gaussian tests, 194 budgets.\n');
    if ~include_appendices, return; end
    a = readtable(file(6,'data.csv'));
    assert(height(a)==75 && all(a.first_omitted==a.M+1) && all(a.tail>0));
    for lambda = [1,2,4]
        b=a(a.lambda==lambda,:);
        assert(isequal(b.M,(2:2:50)'));
        u=lambda*(1-b.x(1));
        for i=1:height(b)
            k=(b.M(i)+1):155;
            terms=exp(-lambda+k.*log(u)-gammaln(k+1));
            assert(abs(sum(terms)/b.tail(i)-1)<5e-12);
        end
        fit=polyfit(log(-log(b.tail)),log(b.M),1);
        assert(max(abs(fit(1)-b.slope))<1e-11);
    end
    b = readtable(file(7,'data.csv'));
    assert(height(b)==5005 && sum(b.selected)==1120 && sum(b.sign_gap)==6);
    assert(all(isnan(b.display_loglog)==(~b.selected | b.sign_gap | b.below_resolution)));
    for alpha=[0.5,1,2,4,8]
        c=b(b.alpha==alpha,:);
        assert(max(abs(c.gamma-flipud(c.gamma)))<1e-10);
        if alpha<=2, assert(all(c.gamma>=0)); else, assert(any(c.gamma<0)); end
    end
    b=readtable(file(8,'data.csv'));
    assert(height(b)==153 && all(abs(b.eta_max-b.M./b.lambda)<1e-11));
    assert(all(b.t==0.25) && all(b.original>=0 & b.improved>=0 & b.gaussian>=0));
    assert(sum(b.gaussian<1e-11)==36);
    fprintf('Passed: 75 series tails, 5005 Fourier coefficients, 153 LCHS samples.\n');
end
