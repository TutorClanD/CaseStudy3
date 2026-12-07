%%Part I checks: make_forward and measure
clear; clc;

%% p = 2, q = 2, w = 0.8 px
p2 = 2; q2 = 2; w2 = 0.8;
P2 = make_pixels_centers(p2);
[Q2, D2g] = make_scanner_geometry(q2);
A2 = make_forward(P2, Q2, D2g, w2);

check('A2 has size [6q^2, p^2]', isequal(size(A2), [24 4]));
check('entries lie in [0,1]',    all(A2(:) >= 0) && all(A2(:) <= 1));

% Row for the ray bottom (0.25,0) -> top (0.25,1). Direction could be stored
% either way, so search for both orderings.
r = find( (Q2(:,1)==0.25 & Q2(:,2)==0 & D2g(:,1)==0.25 & D2g(:,2)==1) | ...
          (D2g(:,1)==0.25 & D2g(:,2)==0 & Q2(:,1)==0.25 & Q2(:,2)==1) );
check('found exactly one bottom-top ray at x = 0.25', numel(r) == 1);

wu2 = w2/p2;
hand_k1 = 1;                                  % pixel 1 sits on the ray: dist = 0
hand_k3 = exp(-0.5^2 / (2*wu2^2));            % pixel 3: dist = 0.5 (your hand calc)
fprintf('pixel 1: code %.6f, hand %.6f\n', A2(r,1), hand_k1);
fprintf('pixel 3: code %.6f, hand %.6f\n', A2(r,3), hand_k3);
check('pixel 1 matches hand value', abs(A2(r,1) - hand_k1) < 1e-12);
check('pixel 3 matches hand value', abs(A2(r,3) - hand_k3) < 1e-12);

% Your second hand calculation (ray bottom (0.25,0) -> right (1,0.25), pixel 2):
% r2 = find( ______ );
% hand_2 = ______;
% check('second hand entry matches', abs(A2(r2,2) - hand_2) < 1e-12);

%% 2. Clamp test
Pc = [0.25, 1.4];  Qc = [0.25, 0];  Dc = [0.25, 1];  wc = 0.4;
Ac = make_forward(Pc, Qc, Dc, wc);
% Clamped: closest point is the detector (distance 0.4), so A = exp(-1/2).
% Unclamped: closest point on the infinite line (distance 0), so A = 1.
fprintf('clamp test: code %.6f, clamped hand %.6f, unclamped would be 1\n', ...
        Ac, exp(-0.5));
check('clamp: distance goes to the endpoint', abs(Ac - exp(-0.5)) < 1e-12);

% Same idea for the other end (pixel below the source):
Ac2 = make_forward([0.25, -0.4], Qc, Dc, wc);
check('clamp at the source end', abs(Ac2 - exp(-0.5)) < 1e-12);

%% 3. Bench scanner (p = 16, q = 12, w = 0.8) and Aref
p = 16; q = 12; w = 0.8;
P = make_pixels_centers(p);
[Q, D, U, sA, sB] = make_scanner_geometry(q);
A = make_forward(P, Q, D, w);
check('bench A has size [864 256]', isequal(size(A), [864 256]));

load('Aref.mat');
check('Aref.A has size [864 256]', isequal(size(Aref.A), [864 256]));

% 3a. Order-independent check (A'A does not see row order)
e1 = norm(A'*A - Aref.A'*Aref.A, 'fro');
fprintf('||A''A - Aref''Aref||_F = %.2e\n', e1);
check('A''A matches Aref', e1 < 1e-8);

% 3b. Every row of A has an exact twin in Aref (matching by distance, not inner product)
G   = A*Aref.A';
Dsq = sum(A.^2,2) + sum(Aref.A.^2,2)' - 2*G;
[dmin, idx] = min(Dsq, [], 2);
fprintf('max row distance = %.2e, unique matches = %d\n', sqrt(max(max(dmin),0)), numel(unique(idx)));
check('each row has a twin in Aref', max(dmin) < 1e-10);
check('the matching is a permutation', numel(unique(idx)) == 864);
e2 = norm(A - Aref.A(idx,:), 'fro');
fprintf('||A - Aref.A(idx,:)||_F = %.2e\n', e2);
check('A equals Aref up to row order', e2 < 1e-8);

% 3c. The literal check from the assignment (depends on row order)
e3 = norm(A - Aref.A, 'fro');
fprintf('||A - Aref.A||_F = %.2e   (assignment target: < 1e-8)\n', e3);
check('direct match with Aref.A', e3 < 1e-8);

%% measure
X0 = make_phantom(p, 'shepp');
x  = X0(:);
check('x is 256-by-1', isequal(size(x), [256 1]));
y0 = A*x;
m  = size(A,1);

[y, v] = measure(A, x, 0);
check('nu = 0: v is all zeros', all(v == 0));
check('nu = 0: y equals A*x',   norm(y - y0) < 1e-12);

rng(1);
[y, v] = measure(A, x, 0.01);
check('y - v equals A*x',      norm((y - v) - y0) < 1e-12);
check('y and v are m-by-1',    isequal(size(y), [m 1]) && isequal(size(v), [m 1]));
ratio = norm(v)/norm(y0);
fprintf('norm(v)/norm(y0) = %.4f (target 0.01)\n', ratio);
check('single draw within 10% of nu', abs(ratio - 0.01) < 0.001);

% Average over many draws: the mean ratio should be very close to nu
nu = 0.01;  ndraw = 200;  rr = zeros(ndraw,1);
for t = 1:ndraw
    [~, vt] = measure(A, x, nu);
    rr(t) = norm(vt)/norm(y0);
end
fprintf('mean ratio over %d draws = %.5f, std = %.5f\n', ndraw, mean(rr), std(rr));
check('mean ratio is close to nu', abs(mean(rr) - nu) < 0.05*nu);

% Two calls give different noise
[~, v1] = measure(A, x, nu);  [~, v2] = measure(A, x, nu);
check('two calls give different noise', norm(v1 - v2) > 0);

function check(name, ok)
    if ok, fprintf('PASS: %s\n', name);
    else,  fprintf('FAIL: %s\n', name); end
end