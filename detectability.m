
function [CR, sig, CNR] = detectability(A, lambda, delta, nu, bgmask)
[m, n] = size(A);
p = sqrt(n);
a = max(delta);  % contrast value

% Contrast recovery:
Rd = reg_recon(A, A*delta, lambda);
CR = max(Rd)/a;

% 10 noise draws, V calculated from nu
x0 = make_phantom(p, 'shepp');
V  = nu*norm(A*x0(:))/sqrt(m) * randn(m, 10);  
XN = reg_recon(A, V, lambda);               

% Sigma (Standard Deviation):
sig = std(XN(bgmask(:), :), 0, 'all');

% Contrast-to-noise ratio:
CNR = a * CR / sig;
end