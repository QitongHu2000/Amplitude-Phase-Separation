function V = aps_strict_grid(A1, A2, t, degree, grid, segments, method)
% Original distinct-index quadrature, evaluated by polynomial squaring.
% The forward dissipative recurrence avoids inverses of decaying operators.
    n = size(A1, 1);
    alpha = 0;
    h = t / (grid * segments);
    base = complex(zeros(n, n, degree + 1));
    if strcmp(method, 'amplitude')
        [vec, vals] = eig(A1, 'vector');
        base(:, :, 1) = vec * diag(expm1(-vals * h)) * vec';
        H = -1i * A2;
    else
        % All powers in the shifted branch share the same positive scalar.
        % Carry it outside the product to avoid forming 1 + (exp(-40)-1).
        if strcmp(method, 'shifted'), alpha = norm(A1, 2); end
        [vec, vals] = eig(A2, 'vector');
        base(:, :, 1) = vec * diag(expm1(-1i * vals * h)) * vec';
        H = alpha * eye(n) - A1;
    end
    if degree > 0, base(:, :, 2) = (eye(n) + base(:, :, 1)) * (h * H); end
    segment = eye(n) + sum(polynomial_power(base, grid), 3);
    V = exp(-alpha*t) * (segment^segments);
end

function C = polynomial_product(A, B)
% Constant coefficients are stored as I + A(:,:,1), avoiding cancellation.
    [n, ~, nk] = size(A);
    C = zeros(size(A), 'like', A);
    C(:, :, 1) = A(:, :, 1) + B(:, :, 1) + A(:, :, 1) * B(:, :, 1);
    small = norm(A(:, :, 1), 2) < 0.5 && norm(B(:, :, 1), 2) < 0.5;
    for j = 2:nk
        if small
            C(:, :, j) = A(:, :, j) + B(:, :, j) ...
                + A(:, :, 1) * B(:, :, j) + A(:, :, j) * B(:, :, 1);
        else
            C(:, :, j) = (eye(n) + A(:, :, 1)) * B(:, :, j) ...
                + A(:, :, j) * (eye(n) + B(:, :, 1));
        end
        for l = 2:j-1
            C(:, :, j) = C(:, :, j) + A(:, :, l) * B(:, :, j-l+1);
        end
    end
end

function out = polynomial_power(base, n)
    out = zeros(size(base), 'like', base);
    while n > 0
        if mod(n, 2), out = polynomial_product(base, out); end
        n = floor(n / 2);
        if n > 0, base = polynomial_product(base, base); end
    end
end
