%% E5.

p = 64; 
q = 32; 
nu = 0.01;
P = make_pixels_centers(p);
[Q, D] = make_scanner_geometry(q);
A = make_forward(P, Q, D, 0.75);
A(A < 1e-6) = 0;  A = sparse(A);

X0 = make_phantom(p, 'shepp');
X1 = add_anomaly(X0, [0.72 0.35], 3, 0.1);       % r = 3, a = 0.1 in tissue of value 0.2
delta = X1(:) - X0(:);
bgmask = abs(X0 - 0.2) < 0.01 & (X1 == X0);     

lamBest = 10;                                    % best lambda from E3
y1 = measure(A, X1(:), nu);
xh = reg_recon(A, y1, lamBest);
Rd = reg_recon(A, A*delta, lamBest);

figure; 
tiledlayout(1,3);
nexttile; 
imagesc(X1); 
axis image; 
colormap(gray); 
title('x_1');

nexttile; 
imagesc(reshape(xh, p, p)); 
axis image; 
title(sprintf('reconstruction, \\lambda = %g', lamBest));

nexttile; 
imagesc(reshape(Rd, p, p)); 
axis image; 
title('R\delta');

lambda = [0.1 1 10 100 1000]';
CR = zeros(5,1); 
sig = zeros(5,1); 
CNR = zeros(5,1);
for t = 1:5
    [CR(t), sig(t), CNR(t)] = detectability(A, lambda(t), delta, nu, bgmask);
end
table(lambda, CR, sig, CNR)


%% E6
lambda = 10;
[r, a, w] = ndgrid([1 2 3 5], [0.05 0.1 0.2], [0.75 3]);
r = r(:); a = a(:); w = w(:);

CR = zeros(24,1); 
sig = zeros(24,1); 
CNR = zeros(24,1);

for t = 1:24
    if t == 1 || w(t) ~= w(t-1)    % only build another A when w changes
        A = make_forward(P, Q, D, w(t));
        A(A < 1e-6) = 0;  A = sparse(A);
    end
    X1 = add_anomaly(X0, [0.72 0.35], r(t), a(t));
    delta = X1(:) - X0(:);
    bgmask = abs(X0 - 0.2) < 0.01 & (X1 == X0);
    [CR(t), sig(t), CNR(t)] = detectability(A, lambda, delta, nu, bgmask);
end
T = table(w, r, a, CR, sig, CNR);
T(T.CNR >= 4, :)


%% D.2 Missing measurements
p = 64; 
q = 32; 
n = p^2; 
lambda = 1;
P = make_pixels_centers(p);
[Q, D, U, sA, sB] = make_scanner_geometry(q);    
% sides: 1 bottom, 2 right, 3 top, 4 left
m = size(Q, 1);
A = make_forward(P, Q, D, 0.75);
A(A < 1e-6) = 0;  A = sparse(A);

% M1. Random dropout
f  = 0.5;
K1 = sort(randperm(m, round((1-f)*m)));

% M2. Blocked side
K2 = find(sA ~= 3 & sB ~= 3);

% M3. One-sided access
K3 = find(ismember(sA, [1 4]) & ismember(sB, [1 4]));

% A_K = S*A 
AK1 = A(K1,:);  AK2 = A(K2,:);  AK3 = A(K3,:);


%% E7.
nu = 0.01;
X0 = make_phantom(p, 'shepp');  x0 = X0(:);
AKs = {A, AK2, AK3};  names = {'full', 'M2', 'M3'};

% |K| and relative error, lambda = 1
for s = 2:3
    xh = reg_recon(AKs{s}, measure(AKs{s}, x0, nu), lambda);
    fprintf('%s: |K| = %d, relative error = %.4f\n', names{s}, size(AKs{s}, 1), norm(xh - x0)/norm(x0));
end

% Recoverability maps diag(R_K) and PSFs, lambda = 1
kTop = 8  + (32-1)*p;  % missing side pixel                          
kBot = 57 + (32-1)*p;  % opposite side pixel                           
ks = [kTop kBot];
rec = zeros(n, 3);  psf = cell(1, 3);

for s = 1:3
    G = full(AKs{s}' * AKs{s});
    Z = (G + lambda*eye(n)) \ G;                 % Z = R_K
    rec(:, s) = diag(Z);
    psf{s} = Z(:, ks);
end


figure; 
tiledlayout(1, 3);
for s = 1:3
    nexttile; 
    imagesc(reshape(rec(:, s), p, p)); 
    axis image; 
    clim([0 1]); 
    title([names{s} ': diag(R_K)']);
end
colorbar;


figure; 
tiledlayout(2, 3);
for b = 1:2
    for s = 1:3
        nexttile; 
        imagesc(reshape(psf{s}(:, b), p, p)); 
        axis image; 
        colorbar;

        if b == 1, tag = 'top pixel'; 
        else, tag = 'bottom pixel'; 
        end

        title(sprintf('%s: PSF, %s (R_{jj} = %.3f)', names{s}, tag, rec(ks(b), s)));
    end
end

% Anomaly in M2, lambda = 10
% near blocked side, middle, opposite side
cs = [0.65 0.80; 0.725 0.50; 0.65 0.225];    
tags = {'near blocked side', 'middle', 'opposite side'};

tissue = abs(X0 - 0.2) < 0.01;
figure; tiledlayout(1, 3);
for t = 1:3
    X1 = add_anomaly(X0, cs(t,:), 3, 0.1);
    delta = X1(:) - X0(:);
    [CR, sig, CNR] = detectability(AK2, 10, delta, nu, tissue & (X1 == X0));
    fprintf('M2, %s: CR = %.3f, CNR = %.2f\n', tags{t}, CR, CNR);
    nexttile; imagesc(reshape(reg_recon(AK2, AK2*delta, 10), p, p)); axis image; title(['R_K\delta, ' tags{t}]);
end


%% E8. 
% M1: error against |K|
fs = [0 0.25 0.5 0.75 0.9];
nK = round((1 - fs)*m);
err = zeros(5, 3);

for i = 1:5
    for d = 1:3
        K = sort(randperm(m, nK(i)));
        xh = reg_recon(A(K,:), measure(A(K,:), x0, nu), lambda);
        err(i, d) = norm(xh - x0)/norm(x0);
    end
end


figure; 
plot(nK, err, 'k.', nK, mean(err, 2), 'b-o', 'MarkerSize', 12);
xline(n, '--', '|K| = n');
xlabel('|K|'); ylabel('relative error'); 
title('M1: error vs |K| (3 draws each)');

% M2 vs M1 
AKs = {AK1, AK2};  names = {'M1 (random)', 'M2 (top blocked)'};
figure; tiledlayout(1, 2);
for s = 1:2
    AK = AKs{s};  
    k = size(AK, 1);
    xh = reg_recon(AK, measure(AK, x0, nu), lambda);
    An = AK ./ sqrt(sum(AK.^2, 2));
    C  = full(An * An');                         % cos of angles between rows of A_K
    meancos = (sum(C(:)) - k)/(k*(k-1));
    G = full(AK' * AK);
    Z = (G + lambda*eye(n)) \ G;
    fprintf('%s: |K| = %d, relative error = %.4f, mean cos = %.4f\n', names{s}, k, norm(xh - x0)/norm(x0), meancos);
    nexttile; imagesc(reshape(diag(Z), p, p)); axis image; clim([0 1]); title([names{s} ': diag(R_K)']);
end
colorbar;


%% D.3 Step 1 Explore

m = 150;  
seeds = 1:20;
names = {'random', 'strongest (A*1)', 'evenly spaced'};
J = zeros(numel(seeds), 3);
for t = 1:numel(seeds)
    D = make_scanner(seeds(t));
    M = size(D.A, 1);
    [~, order] = sort(sum(D.A, 2), 'descend');
    J(t, 1) = score_design(D, randperm(M, m)');
    J(t, 2) = score_design(D, order(1:m));
    J(t, 3) = score_design(D, round(linspace(1, M, m))');
end

table(seeds', J(:,1), J(:,2), J(:,3), 'VariableNames', {'seed', 'random', 'strongest', 'evenly'})
mean(J)

figure; 
boxchart(J); 
xticklabels(names); 
ylabel('J'); 
title('Score distribution on 20 practice scanners');

% Sensitivity maps for failing strategy: 'strongest' measurements, scanner 1
D = make_scanner(1);  p = D.p;
[~, order] = sort(sum(D.A, 2), 'descend');
S = order(1:m);
figure; tiledlayout(1, 5);
for k = [1 75 150]
    nexttile; 
    imagesc(reshape(D.A(S(k), :), p, p)); 
    axis image; 
    clim([0 1]); 
    title(sprintf('chosen row %d', k));
end

nexttile; 
imagesc(reshape(sum(D.A(S, :), 1), p, p)); 
axis image; 
colorbar; 
title('coverage of the chosen rows');

% D.3 Step 3 - Evaluate designed strategy
Jmine = zeros(numel(seeds), 1);
for t = 1:numel(seeds)
    D = make_scanner(seeds(t));
    Jmine(t) = score_design(D, choose_measurements(D.A, m));
end
J = [J, Jmine];
names{4} = 'least overlap (designed)';
table(mean(J)', min(J)', 'RowNames', names, 'VariableNames', {'meanJ', 'worstJ'})


