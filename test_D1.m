%% add_anomaly test: p = 4, disk centered on pixel (2,3)
% Expected: 1 only at X(2,3)
X = add_anomaly(zeros(4), [0.625 0.625], 0.5, 1)

% Expected: 1 at X(2,3) and its 4 neighbors (plus shape), 0 elsewhere
X = add_anomaly(zeros(4), [0.625 0.625], 1.2, 1)

%% detectability test: one-pixel anomaly with CR = R_jj (bench, sharp)
p = 16; 
lambda = 1;
P = make_pixels_centers(p);
[Q, D] = make_scanner_geometry(12);
A = make_forward(P, Q, D, 0.8);
i = 8; 
j = 8; 
k = i + (j-1)*p;
X0 = make_phantom(p, 'shepp');
X1 = add_anomaly(X0, P(k,:), 0.5, 0.1);
delta = X1(:) - X0(:);
[CR, sig, CNR] = detectability(A, lambda, delta, 0.01, X1 == X0);
PSF = reg_recon(A, A(:,k), lambda);

% Expected: CR equals R_jj (both 0.5943)
CR
Rjj = PSF(k)