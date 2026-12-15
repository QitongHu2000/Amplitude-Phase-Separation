function results = aps_resource_scan()
% Expected-query upper budgets for specified finite circuits under common access.
    % Use the multiscale Bloch case of Fig. 3 in all three panels.
    bloch.Omega = [0.50; 0.80; 1.10];
    bloch.T1 = 0.2;
    bloch.T2 = 0.1;
    bloch.m0 = [1; 0.15; 0.70];
    bloch.m0 = bloch.m0/norm(bloch.m0);
    G = 4;  % One a priori norm-ratio upper bound for all three sweeps.
    accuracy = 1e-4;

    % Panel (b) connects the original rate in (c) to the largest rate in (a).
    t_ref = bloch.T2;
    rates = logspace(log10(1/bloch.T2),log10(1/bloch.T2)+3,31);
    times = logspace(log10(1/rates(end)),log10(t_ref),31);
    assert(norm(bloch.Omega)*t_ref < log(2));
    fixed_M = amplitude_order(norm(bloch.Omega)*t_ref,accuracy/(8*G));
    rows = {};
    for t = times
        rows{end+1} = point('time',t,t,rates(end),bloch,accuracy,G,fixed_M); %#ok<AGROW>
    end
    for rate = rates
        rows{end+1} = point('dissipation',rate*t_ref,t_ref,rate,bloch,accuracy,G,0); %#ok<AGROW>
    end
    for accuracy = logspace(-2,-8,13)
        rows{end+1} = point('precision',accuracy,t_ref,1/bloch.T2,bloch,accuracy,G,0); %#ok<AGROW>
    end
    results = struct2table(vertcat(rows{:}));
end

function rows = point(sweep,x,t,rate,bloch,accuracy,G,fixed_M)
    m0 = bloch.m0;
    omega = bloch.Omega;
    A1 = diag([rate,rate,1/bloch.T1]);
    A2 = 1i*[0,-omega(3),omega(2);omega(3),0,-omega(1);-omega(2),omega(1),0];
    ref = expm(-(A1+1i*A2)*t)*m0;
    ratio = 1/norm(ref);
    % The scan parameters specify this norm, so no commutator oracle is used.
    comm = abs(rate-1/bloch.T1)*hypot(omega(1),omega(2));
    assert(abs(norm(A1*A2-A2*A1,2)-comm) < 1e-12*max(1,comm));
    assert(ratio <= G && comm > 0);
    args = {A1,A2,t,m0,ref,accuracy,G};
    rows = [phase_point(args{:}); amplitude_point(args{:},comm,0)];
    if fixed_M > 0
        fixed = amplitude_point(args{:},comm,fixed_M);
        assert(fixed.M == fixed_M);
        fixed.method = "Amplitude-driven (fixed M)";
        rows(end+1) = fixed;
    end
    if strcmp(sweep,'precision')
        rows(end+1) = trotter_point(args{:},comm);
    end
    for i = 1:numel(rows)
        rows(i).sweep = string(sweep);
        rows(i).x = x;
        rows(i).time = t;
        rows(i).A1max = norm(A1,2);
        rows(i).A2max = norm(A2,2);
        rows(i).commutator = comm;
        rows(i).epsilon = accuracy;
        rows(i).norm_ratio = ratio;
        rows(i).ratio_bound = G;
        rows(i).T1 = bloch.T1;
        rows(i).T2 = 1/rate;
        rows(i).Omega_x = omega(1);
        rows(i).Omega_y = omega(2);
        rows(i).Omega_z = omega(3);
    end
end

function row = phase_point(A1,A2,t,m0,ref,accuracy,G)
    a = max(norm(A1,2),norm(A2,2));
    Nt = max(1,ceil(12*a*t));
    dt = t/Nt;
    eta = accuracy/(8*G);
    Nm = 2^nextpow2(16*Nt/eta);
    M = 0;
    while gammainc(a*dt,M+1,'lower') > eta/(16*Nt)
        M = M+1;
    end
    d = size(A1,1);
    shift = zeros(M+1);
    if M > 0, shift(2:end,1:end-1) = eye(M); end
    B = kron(eye(M+1),a*eye(d)+1i*A2) + 2*kron(shift,A1-a*eye(d));
    segment = power_increment(-dt/Nm*B,Nm);
    first_M = NaN;
    delta = zeros(d);
    for k = 0:M
        delta = delta + 2^(-k)*segment(k*d+(1:d),1:d);
        if isnan(first_M)
            % Test only the direction. A low-order trial may shrink below
            % realmin even when its normalized direction is well defined.
            y = m0;
            for step = 1:Nt
                y = y + delta*y;
                ny = norm(y);
                if ~isfinite(ny) || ny==0, break; end
                y = y/ny;
            end
            if isfinite(ny) && ny>0 && state_error(y,ref)<=accuracy
                first_M = k;
            end
        end
    end
    % Restore the unscaled, certified vector only once, at order M.
    % Its norm and raw error enter the two certificates below.
    v = m0 + power_increment(delta,Nt)*m0;
    assert(~isnan(first_M) && first_M<=M && norm(v)>0);
    inv = inverse_budget(Nt,6,1/(240*Nt),eta);
    % Two joint-matrix branches use B. Each can make two square-root
    % calls for A1 and one A2 call; no sharing between branches is assumed.
    seg_bound = eta/8*exp(eta/8);
    row = record("Phase-driven",Nt,M,Nm,0,0,first_M,inv,0,4,2, ...
        v,ref,inv.error,seg_bound+inv.error,accuracy,G);
end

function row = amplitude_point(A1,A2,t,m0,ref,accuracy,G,comm,min_order)
    a1 = norm(A1,2); a2 = norm(A2,2);
    Nt = 1+floor(a2*t/log(2));
    dt = t/Nt;
    eta = accuracy/(8*G);
    segment_tol = eta/Nt;
    M = max(min_order,amplitude_order(a2*dt,segment_tol));
    Nm = 2^nextpow2(max([1,M,3*dt^2*(comm+a2^2)/segment_tol]));
    factor_tol = segment_tol/(6*(2*M+1));
    [R,NA,degree] = gaussian_budget(a1*dt,factor_tol);
    first_M = NaN;
    for k = 0:M
        V = aps_strict_grid(A1,A2,dt,k,Nm,1,'amplitude');
        v = V^Nt*m0;
        if isnan(first_M) && state_error(v,ref) <= accuracy, first_M = k; end
    end
    inv = inverse_budget(Nt,3,1/(12*Nt),eta);
    % Explicitly check the small coarse clock on the reference segment.
    clock_v = clock_output(V,Nt,inv)*m0;
    assert(norm(clock_v-v) <= inv.error+5e-13);
    impl_bound = inv.error + Nt*2*(M+1)*factor_tol*exp(1/4);
    total_bound = inv.error + eta*exp(1/8);
    row = record("Amplitude-driven",Nt,M,Nm,R,NA,first_M,inv,degree, ...
        (M+1)*degree,M,v,ref,impl_bound,total_bound,accuracy,G);
    row.clocked_core_error = state_error(clock_v,ref);
end

function M = amplitude_order(tau,segment_tol)
    M = 0;
    while 2*tau^(M+1)/factorial(M+1) > segment_tol/3
        M = M+1;
    end
end

function row = trotter_point(A1,A2,t,m0,ref,accuracy,G,comm)
    eta = accuracy/(8*G);
    steps = max(1,ceil(t^2*comm/(2*eta)));
    h = t/steps;
    tol = eta/(2*steps);
    [R,NA,degree] = gaussian_budget(norm(A1,2)*h,tol);
    substeps = max(1,ceil(norm(A2,2)*h/log(2)));
    u = norm(A2,2)*h/substeps;
    k = 0;
    while exp(u)*u^(k+1)/factorial(k+1) > tol/(4*substeps)
        k = k+1;
    end
    [W,L] = eig(A1,'vector'); D = W*diag(expm1(-L*h))*W';
    [W,L] = eig(A2,'vector'); U = W*diag(expm1(-1i*L*h))*W';
    v = m0 + power_increment(D+U+D*U,steps)*m0;
    % Normalization two permits the same randomized amplification rule.
    inv = struct('degree',1,'normalization',2,'error',0);
    row = record("Lie--Trotter",steps,NaN,NaN,R,NA,NaN,inv,degree, ...
        steps*degree,steps*3*k*substeps,v,ref,eta,2*eta,accuracy,G);
    row.clock_degree = 0;
end

function [R,NA,degree] = gaussian_budget(tau,tol)
    % Appendix C.1.2, Lemma C.2, Eqs. (C7)-(C8) for an APS gap.
    R = 2*sqrt(log((128/6)/tol));
    NA = 2^nextpow2(max(2,(128/6)*R^2*(1+R+sqrt(tau))/tol));
    % Opposite nodes give a cosine of the controlled Hermitian signal.
    % Normalize its even Taylor polynomial by 1+tol/8.
    S = R*sqrt(tau); degree = 0;
    while (degree+2)*log(S)-gammaln(degree+3) > log(tol/8)
        degree = degree+2;
    end
end

function inv = inverse_budget(Nt,beta,cutoff,tol)
    % See the polynomial and uniform error estimate in METHODS.md.
    n = 2*ceil((2/cutoff-1)/2)+1;
    k = 2*ceil((8*log(1/(beta*cutoff*Nt*tol))-1)/2)+1;
    inv = struct('degree',2*(n-1)*k-1,'normalization',2*n/(beta*Nt), ...
        'error',exp(-k/8)/(beta*cutoff*Nt),'n',n,'k',k,'beta',beta);
end

function V = clock_output(segment,Nt,inv)
    d = size(segment,1); clock = eye(3*Nt*d);
    for j = 1:3*Nt-1
        edge = eye(d);
        if j>=Nt && j<2*Nt, edge = segment; end
        clock(j*d+(1:d),(j-1)*d+(1:d)) = -edge;
    end
    [U,S,W] = svd(clock/inv.beta,'econ');
    x = diag(S);
    y = 1-(sin(inv.n*asin(x))./(inv.n*x)).^2;
    half = (inv.k+1)/2;
    p = betainc(max(0,min(1,y)),half,half)./(2*inv.n*x);
    inverse = W*diag(p)*U';
    initial = kron([ones(Nt,1);zeros(2*Nt,1)]/sqrt(Nt),eye(d));
    final = kron([zeros(2*Nt,1);ones(Nt,1)]/sqrt(Nt),eye(d));
    V = inv.normalization*(final'*inverse*initial);
end

function row = record(method,Nt,M,Nm,R,NA,first_M,inv,degree,root_calls,a2_calls, ...
        v,ref,impl_bound,total_bound,accuracy,G)
    % Counts include inverses. A single trial uses J full encodings on
    % average and succeeds with probability >=1/4.
    J = ceil(inv.normalization/(1/G-total_bound));
    root_budget = 4*J*inv.degree*root_calls;
    a2_budget = 4*J*inv.degree*a2_calls;
    measured = state_error(v,ref);
    certified = 2/norm(ref)*(norm(v-ref)+impl_bound);
    assert(measured<=accuracy && certified<=accuracy && 2*G*total_bound<=accuracy);
    row = struct('method',method,'Nt',Nt,'M',M,'Nm',Nm,'R',R,'NA',NA, ...
        'first_core_M',first_M,'clock_degree',inv.degree,'cosine_degree',degree, ...
        'normalization',inv.normalization,'amplified_calls_bound',4*J, ...
        'sqrtA1_queries',root_budget,'A2_queries',a2_budget,'queries',root_budget+a2_budget, ...
        'core_error',measured,'clocked_core_error',NaN,'state_error_bound',certified, ...
        'uniform_state_error_bound',2*G*total_bound);
end

function result = power_increment(increment,n)
% (I+increment)^n-I, including grids too fine for I+increment to be rounded first.
    result = zeros(size(increment));
    while n>0
        if mod(n,2), result = result+increment+result*increment; end
        n = floor(n/2);
        if n>0, increment = 2*increment+increment*increment; end
    end
end

function value = state_error(v,ref)
    if ~all(isfinite(v)) || norm(v)==0, value = Inf; return; end
    value = norm(v/norm(v)-ref/norm(ref));
end
