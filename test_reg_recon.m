clear; clc; rng(1);

%% Bench Scanner (Sharp/Blurry)
p = 16; q = 12;
P = make_pixels_centers(p);
[Q, D] = make_scanner_geometry(q);
wb = [0.8, 2];  names = {'sharp','blurry'};
X0 = make_phantom(p, 'shepp');  x = X0(:);
Ab = cell(1,2);
for s = 1:2
    Ab{s} = make_forward(P, Q, D, wb(s));
end
n = p^2;

%% (i) Tiny lambda vs Normal + pinv (Bench)
lam = 1e-8;
for s = 1:2
    A = Ab{s};  y = A*x;
    xr = reg_recon(A, y, lam);
    xn = (A'*A) \ (A'*y);
    xp = pinv(A) * y;
    fprintf('%s: |xr-xn| = %.2e, |xr-xp| = %.2e, |xr-x|/|x| = %.2e\n', names{s}, ...
        norm(xr-xn), norm(xr-xp), norm(xr-x)/norm(x));
end
% We expect blurry agreement to be worse. Since matrix A for the bench 
% scanner is tall, the reconstruction of x would be a least squares solution, 
% which would have a minimum relative error (while still over zero), and 
% $max_ij|R_ij - I_ij|$  would be larger for a blurry w. In this case there 
% are no noises introduced and that the exact pseudo-inverse is acquired.

%% (ii) Both agree (Checkpoint matrix & Bench)
Ac = [1 0 1 0; 0 1 0 1; 1 1 0 0];
yc = Ac(:,1);
lam = 0.5;
xa = (Ac'*Ac + lam*eye(4)) \ (Ac'*yc);            % n x n form
xb = Ac' * ((Ac*Ac' + lam*eye(3)) \ yc);          % m x m form
n = p^2;
check('checkpoint: both forms agree', norm(xa - xb) < 1e-12);

for s = 1:2
    A = Ab{s};  y = A*x;  m = size(A,1);
    xa = ((A' * A) + (lam * speye(n))) \ (A' * y);                    % n x n form on the bench
    xb = A' * (((A * A') + (lam * speye(m))) \ y);                    % m x m form on the bench
    fprintf('%s: ||xa - xb|| = %.2e\n', names{s}, norm(xa - xb));
    check(sprintf('%s: both forms agree', names{s}), norm(xa - xb) < 1e-8*norm(xa));
    check(sprintf('%s: reg_recon matches both', names{s}), norm(reg_recon(A, y, lam) - xa) < 1e-8*norm(xa));
end

%% (iii) reg_recon on a column equals a column of R (Bench)
lam = 1;
for s = 1:2
    A = Ab{s};
    n = size(A, 2);
    R = inv(A'*A + lam*eye(n)) * (A'*A);    % explicit inverse allowed on bench only
    j = 120;                                % center pixel
    err = norm(reg_recon(A, A(:,j), lam) - R(:,j));
    fprintf('%s: column %d error = %.2e\n', names{s}, j, err);
    check(sprintf('%s: PSF column matches R', names{s}), err < 1e-8);
    fprintf('%s: R(j,j) = %.4f, max|R| = %.4f\n', names{s}, R(j,j), max(abs(R(:))));
end

%% (iv) Checkpoint through reg_recon
xl_hand = [11; 4; 5; -2]/21;
xp_hand = [3; 1; 1; -1]/4;
check('checkpoint: lambda = 1 matches (11,4,5,-2)/21', norm(reg_recon(Ac, yc, 1) - xl_hand) < 1e-12);
check('checkpoint: tiny lambda approaches (3,1,1,-1)/4', norm(reg_recon(Ac, yc, 1e-10) - xp_hand) < 1e-6);

%% (v) Timing @ p = 32: pinv vs reg_recon
p32 = 32;  q32 = 12;
P32 = make_pixels_centers(p32);
[Q32, D32] = make_scanner_geometry(q32);
A32 = make_forward(P32, Q32, D32, 0.8);
y32 = A32 * ones(p32^2, 1);
tic; xp = pinv(A32) * y32; t_pinv = toc;
tic; xr = reg_recon(A32, y32, 1e-6); t_reg = toc;
fprintf('p=32: pinv %.2f s, reg_recon %.3f s\n', t_pinv, t_reg);
% Why don't we use pinv at p = 64?: We don't use pinv at p=64 for a few
% reasons, some of the primary being that it simply takes up far too much
% memory and has way too long of a run time when we use p = 64 due to the
% compilation of a matrix 16x as large. On top of those hardware
% limitations, the function pinv would also result in wasted worked since
% it compiles the entire pseudo-inverse just to use it only at one point.

%% Helper
function check(name, ok)
if ok, fprintf('PASS: %s\n', name);
else,  fprintf('FAIL: %s\n', name); end
end