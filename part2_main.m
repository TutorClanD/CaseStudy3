%% C.4 experiments (bench scanner)
clear; clc; rng(1);
p = 16; q = 12;
P = make_pixels_centers(p);
[Q, D] = make_scanner_geometry(q);
wb = [0.8, 2];  names = {'sharp','blurry'};
x = make_phantom(p,'shepp');  x = x(:);
n = p^2;
Ab = cell(1,2);
for s = 1:2, Ab{s} = make_forward(P, Q, D, wb(s)); end

%% E1: Perfect Data
for s = 1:2
    A  = Ab{s};  y = A*x;
    Ap = pinv(A);          % exact A-dagger
    xh = Ap * y;           % reconstruction from data
    R  = Ap * A;
    fprintf('%s: rel err = %.2e, max|R-I| = %.2e\n', names{s}, ...
        norm(xh-x)/norm(x), max(max(abs(R - eye(n)))));
end
% Property from C.1: For a tall A with independent columns, A is 
% left-invertible, so A†A = I which is why R should equal I and the error 
% should be near zero with exact data.

%% E2: Noise and Scattering
nus = [0.001 0.01 0.05];  ndraw = 20;
for s = 1:2
    A = Ab{s};  Ap = pinv(A);  y0 = A*x;
    for k = 1:numel(nus)
        errs = zeros(ndraw,1);
        for d = 1:ndraw
            [y, v] = measure(A, x, nus(k));
            errs(d) = norm((Ap * y) - x) / norm(x);       % relative error of Ap * y
        end
        rms_v  = nus(k) * rms(y0);
        predict = (rms_v * norm(Ap,'fro')) / norm(x);
        fprintf('%s nu=%.3f: mean err = %.3f, err/nu = %.1f, rule of thumb = %.3f\n', ...
            names{s}, nus(k), mean(errs), mean(errs)/nus(k), predict);
    end
end
% Plot one failed reconstruction



%% E3: Penalty (bench)
nu = 0.01;
lams = 10.^(-3:3);
ndraw = 5;
nl = numel(lams);
err_tot = zeros(2,nl);  err_blur = zeros(2,nl);
err_noise = zeros(2,nl); resid = zeros(2,nl);
vnorm = zeros(2,1);

for s = 1:2
    A = Ab{s};  y0 = A*x;
    for k = 1:nl
        err_blur(s,k) = norm(reg_recon(A, y0, lams(k)) - x);
        et = 0; en = 0; rs = 0; vn = 0;
        for d = 1:ndraw
            [y, v] = measure(A, x, nu);
            xh = reg_recon(A, y, lams(k));
            et = et + norm(xh - x) / norm(x);         % relative error of xh
            en = en + norm(reg_recon(A, v, lams(k)));
            rs = rs + norm((A * xh) - y);
            vn = vn + norm(v);
        end
        err_tot(s,k)   = et/ndraw;
        err_noise(s,k) = en/ndraw;
        resid(s,k)     = rs/ndraw;
        vnorm(s)       = vn/ndraw;
    end
end

%% Plots
figure; tiledlayout(1,2);
for s = 1:2
    nexttile;
    loglog(lams, err_tot(s,:), '-o', lams, err_blur(s,:)/norm(x), '--', ...
        lams, err_noise(s,:)/norm(x), ':');
    xlabel('\lambda'); ylabel('relative error'); title(names{s});
    legend('total','blur','noise','Location','best');
end

%% Choosing lambda
for s = 1:2
    [~, kbest] = min(err_tot(s,:));
    kres = find(resid(s,:) <= 1.1*vnorm(s), 1, 'last');
    fprintf('%s: error-minimizing lambda = %g, residual-rule lambda = %g (||v|| = %.3f)\n', ...
        names{s}, lams(kbest), lams(kres), vnorm(s));
end

%% Reconstructions (blurry or sharp)
s = 1;  A = Ab{s};  [y, v] = measure(A, x, nu);
figure; tiledlayout(1,3);
[~, kb] = min(err_tot(1,:));
for k = [1, kb, nl]
    nexttile;
    imagesc(reshape(reg_recon(A, y, lams(k)), p, p));
    axis image; colormap(gray); title(sprintf('\\lambda = %g', lams(k)));
end

