function V = aps_gaussian_segment(A1, A2, t, M, Nm, Nt, R, NA)
% Strictly ordered insertions with a normalized finite Gaussian on every gap.
    d = size(A1, 1);
    if t == 0
        V = eye(d);
        return
    end
    h = t/(Nm*Nt);
    [basis, lambda] = eig(A1, 'vector');
    B = -1i * (basis' * A2 * basis);
    assert(NA>=2 && NA==fix(NA) && R>0 && Nm>=1 && Nt>=1);
    times = (0:Nm)'*h;
    gaps = zeros(Nm+1,d);
    % Every insertion history has total gap length t/Nt. A scalar tilt
    % preserves all histories and keeps FFT noise small for a decaying state.
    rate = min(max(min(real(lambda)),0),20/t);
    tilt = exp(rate*times);
    for j = 1:d
        x = sqrt(times*max(real(lambda(j)),0));
        gaps(:,j) = tilt.*finite_gaussian(x,R,NA);
    end
    gaps(1,:) = 1;
    % Enforce distinct insertion times. At order zero the first gap may be zero.
    kernel = gaps;
    kernel(1,:) = 0;
    nfft = 2^nextpow2(2*Nm+1);
    spectrum = fft(kernel,nfft,1);
    segment = complex(zeros(d));
    for col = 1:d
        term = zeros(Nm+1,d);
        term(:,col) = gaps(:,col);
        segment(:,col) = term(end,:).';
        for k = 1:M
            conv = ifft(spectrum.*fft(term*B.',nfft,1),[],1);
            term = h*conv(1:Nm+1,:);
            segment(:,col) = segment(:,col) + term(end,:).';
        end
    end
    V = exp(-rate*t)*basis*(segment^Nt)*basis';
end

function value = finite_gaussian(x,R,NA)
% Evaluate the same finite midpoint sum, including its discrete normalization.
% The dual sum avoids cancellation near exp(-40). This is a classical
% evaluation technique only. Neither the algorithm nor its budget changes.
    step = 2*R/NA;
    if mod(NA,2) || step>0.25 || R<6 || max(x)>8
        eta = -R+((0:NA-1)+0.5)*step;
        weights = exp(-eta(:).^2/4);
        value = cos(x*eta)*(weights/sum(weights));
        return;
    end
    % Poisson summation on the infinite half-cell lattice gives
    % sum_{l in Z} (-1)^l exp(-(x+2*pi*l/step)^2). For step<=1/4
    % and |x|<=8 the l~=0 terms together are smaller than 1e-125.
    % Subtract the two omitted tails through eta=20. The remaining
    % absolute mass is below erfc(10), including the x=0 denominator.
    last = ceil(20/step);
    eta = ((NA/2:last-1)+0.5)*step;
    w = (step/sqrt(pi))*exp(-eta(:).^2/4);
    value = (exp(-x.^2)-cos(x*eta)*w)/(1-sum(w));
end
