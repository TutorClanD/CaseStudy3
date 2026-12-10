function xh = reg_recon(A, y, lambda)
[m, n] = size(A);
if n <= m
    xh = ((A' * A) + (lambda * speye(n))) \ (A' * y);          % n x n form
else
    z  = ((A * A') + (lambda * speye(m))) \ y;               % m x m form
    xh = A' * z;
end
end