clear; clc; rng(1);
p = 16; q = 12;
P = make_pixels_centers(p);
[Q, D] = make_scanner_geometry(q);
x = make_phantom(p,'shepp');  x = x(:);
wb = [0.8, 2];  names = {'sharp','blurry'};
nu = 0.01;
lams = 10.^(-3:3);  nl = numel(lams);
ndraw = 5;

err_match  = zeros(2,nl);
err_mis    = zeros(2,nl);
err_mis_nn = zeros(2,nl);

for s = 1:2
    Amodel = make_forward(P, Q, D, wb(s));
    Atrue  = make_forward(P, Q, D, 1.3*wb(s));
    m = size(Amodel,1);

    Vm = zeros(m, ndraw);  Vt = zeros(m, ndraw);
    for d = 1:ndraw
        [~, Vm(:,d)] = measure(Amodel, x, nu);
        [~, Vt(:,d)] = measure(Atrue,  x, nu);
    end
    Ym = Amodel*x + Vm;            % matched data
    Yt = Atrue*x  + Vt;            % mismatched data
    Y0 = Atrue*x;                  % mismatched, noiseless

    for k = 1:nl
        Xm = reg_recon(Amodel, Ym, lams(k));
        Xt = reg_recon(Amodel, Yt, lams(k));
        X0 = reg_recon(Amodel, Y0, lams(k));
        err_match(s,k)  = mean(vecnorm(Xm - x)) / norm(x);
        err_mis(s,k)    = mean(vecnorm(Xt - x)) / norm(x);
        err_mis_nn(s,k) = norm(X0 - x) / norm(x);
    end
end

%% Print results
for s = 1:2
    [emt, kt] = min(err_match(s,:));
    [emm, km] = min(err_mis(s,:));
    [enn, kn] = min(err_mis_nn(s,:));
    fprintf('%s: matched min err %.3f at lambda %g | mismatched min err %.3f at lambda %g | no-noise mismatch min err %.3f at lambda %g\n', ...
        names{s}, emt, lams(kt), emm, lams(km), enn, lams(kn));
end

%% Plot
figure; tiledlayout(1,2);
for s = 1:2
    nexttile;
    loglog(lams, err_match(s,:), '-o', lams, err_mis(s,:), '-s', lams, err_mis_nn(s,:), '--');
    xlabel('\lambda'); ylabel('relative error'); title(names{s});
    legend('matched','mismatched (1.3w)','mismatched, no noise','Location','best');
end