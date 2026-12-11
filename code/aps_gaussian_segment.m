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
    eta = -R + ((0:NA-1) + 0.5)*(2*R/NA);
    weights = exp(-eta(:).^2/4);
    weights = weights/sum(weights);
    times = (0:Nm)'*h;
    gaps = zeros(Nm+1, d);
    for j = 1:d
        gaps(:,j) = cos(sqrt(times*max(real(lambda(j)),0))*eta)*weights;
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
    V = basis*(segment^Nt)*basis';
end
