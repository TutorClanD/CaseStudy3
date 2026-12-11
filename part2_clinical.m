clear; clc; rng(1);
load('Aclin.mat');
p = 64;  n = p^2;
P = make_pixels_centers(p);
x = make_phantom(p,'shepp');  x = x(:);
names = {'sharp','blurry'};

%% E3: Penalty (clinical)
nu = 0.01;
lams = 10.^(-3:3);
ndraw = 5;
nl = numel(lams);
err_tot = zeros(2,nl);  err_blur = zeros(2,nl);
err_noise = zeros(2,nl); resid = zeros(2,nl);
vnorm = zeros(2,1);

for s = 1:2
    A = Asp{s};  y0 = A*x;  m = size(A,1);
    tic

    V = zeros(m, ndraw);
    for d = 1:ndraw
        [~, V(:,d)] = measure(A, x, nu);
    end
    Y = y0 + V;
    vnorm(s) = mean(vecnorm(V));

    for k = 1:nl
        xb = reg_recon(A, y0, lams(k)); 
        Xn = reg_recon(A, V, lams(k));
        Xh = xb + Xn;

        err_blur(s,k)  = norm(xb - x);
        err_tot(s,k)   = mean(vecnorm(Xh - x)) / norm(x);
        err_noise(s,k) = mean(vecnorm(Xn));
        resid(s,k)     = mean(vecnorm(A*Xh - Y));
    end
    fprintf('%s done in %.1f s\n', names{s}, toc);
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
s = 1;  A = Asp{s};  [y, v] = measure(A, x, nu);
figure; tiledlayout(1,3);
[~, kb] = min(err_tot(1,:));
for k = [1, kb, nl]
    nexttile;
    imagesc(reshape(reg_recon(A, y, lams(k)), p, p));
    axis image; colormap(gray); title(sprintf('\\lambda = %g', lams(k)));
end

%% E4: PSF atlas (clinical, sharp)
A    = Asp{1};                              % sharp clinical scanner (w = 0.75 px)
lams = [0.1 1 10];
labels = {'center','mid-edge','corner'};

ks = [32 + (32-1)*p,  32 + (1-1)*p,  1 + (1-1)*p];
fprintf('pixel indices: %s\n', mat2str(ks));
disp(P(ks,:));                              % proof: should be near (0.5,0.5), (0.008,0.5), (0.008,0.992)

d2 = zeros(n, 3);
for a = 1:3
    d2(:,a) = sum((P - P(ks(a),:)).^2, 2) * p^2;
end

peak = zeros(3,3);  rho = zeros(3,3);
PSF  = cell(1,3);
for b = 1:3
    tic
    PSF{b} = reg_recon(A, full(A(:,ks)), lams(b));
    fprintf('lambda = %g done in %.1f s\n', lams(b), toc);
    for a = 1:3
        r = PSF{b}(:,a);
        peak(a,b) = r(ks(a));
        rho(a,b)  = sqrt(sum(d2(:,a) .* r.^2) / sum(r.^2));
    end
end

%% PSF images (3 pixels x 3 lambdas)
figure; tiledlayout(3,3);
for a = 1:3
    for b = 1:3
        nexttile;
        imagesc(reshape(PSF{b}(:,a), p, p)); axis image; colormap(gray); colorbar;
        title(sprintf('%s, \\lambda=%g (peak %.2f)', labels{a}, lams(b), peak(a,b)));
    end
end

%% Tables
vn = {'lam0p1','lam1','lam10'};
disp('Peak R_jj (1 is perfect):');   disp(array2table(peak, 'VariableNames', vn, 'RowNames', labels));
disp('RMS spread rho_j (pixels):');  disp(array2table(rho,  'VariableNames', vn, 'RowNames', labels));