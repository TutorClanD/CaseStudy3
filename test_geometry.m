function [Q, D, U, sideA, sideB] = test_geometry(q)

%% test_geometry.m
clear; clc;

%% 1. Pixel centers, p = 2 (compare with your hand calculation)
P_hand = [ ______ ];                 % 4-by-2, rows k = 1..4, from your hand work
P2 = make_pixel_centers(2);
disp('P (code) | P (hand)'); disp([P2, P_hand]);
check('p=2 centers match hand values', norm(P2 - P_hand, 'fro') < 1e-12);

%% 2. Pixel centers, sizes and ranges (p = 16 and 64)
for p = [16 64]
    Pp = make_pixel_centers(p);
    check(sprintf('p=%d: size is [p^2 2]', p),  isequal(size(Pp), [p^2 2]));
    check(sprintf('p=%d: min is 1/(2p)', p),    abs(min(Pp(:)) - 1/(2*p)) < 1e-12);
    check(sprintf('p=%d: max is 1-1/(2p)', p),  abs(max(Pp(:)) - (1 - 1/(2*p))) < 1e-12);
end

%% 3. Scanner geometry, q = 2 (compare with your hand table)
q = 2;  m = 6*q^2;
[Q, D, U, sA, sB] = make_scanner_geometry(q);

check('size(Q) = [6q^2 2]', isequal(size(Q), [m 2]));
check('size(D) = [6q^2 2]', isequal(size(D), [m 2]));
check('size(U) = [6q^2 2]', isequal(size(U), [m 2]));
check('U = D - Q',          norm(U - (D - Q), 'fro') < 1e-14);

%% 4. Boundary and different-sides checks
onBoundary = @(Z) all(any(Z == 0 | Z == 1, 2));
check('every source is on the boundary',   onBoundary(Q));
check('every detector is on the boundary', onBoundary(D));
check('sideA ~= sideB for all rows',       all(sA ~= sB));
check('labels are in 1..4', all(ismember([sA; sB], 1:4)));

%% 5. Each of the 6 side-pairs appears exactly q^2 times
pairs = nchoosek(1:4, 2);
counts = zeros(6, 1);
for r = 1:6
    counts(r) = sum(sA == pairs(r,1) & sB == pairs(r,2));
end
check('each side-pair has q^2 measurements', all(counts == q^2));
check('total count is 6q^2', sum(counts) == m);

%% 6. Does each label match the actual point location?
% Hint: bottom = 1 means y == 0, right = 2 means x == 1,
%       top = 3 means y == 1, left = 4 means x == 0.
% Write a check that the sources labeled sideA == 1 all have y == 0, and do
% the same for the other three labels, and for the detectors with sideB.
% ______

%% 7. First block (bottom -> right): compare with your hand table
Q_first_hand = [ ______ ];           % 4-by-2, expected Q(1:4,:)
D_first_hand = [ ______ ];           % 4-by-2, expected D(1:4,:)
disp('Q(1:4,:) code | hand'); disp([Q(1:4,:), Q_first_hand]);
disp('D(1:4,:) code | hand'); disp([D(1:4,:), D_first_hand]);
check('first block sources match hand', norm(Q(1:4,:) - Q_first_hand, 'fro') < 1e-12);
check('first block detectors match hand', norm(D(1:4,:) - D_first_hand, 'fro') < 1e-12);

%% 8. Segment lengths
len = vecnorm(U, 2, 2);
check('no zero-length segments', all(len > 0));
hand_lengths = [ ______ ];           % the three you computed by hand
for h = hand_lengths
    check(sprintf('hand length %.4f appears in code', h), any(abs(len - h) < 1e-12));
end
fprintf('min length = %.4f, max length = %.4f (max must be <= sqrt(2))\n', ...
        min(len), max(len));
check('all lengths <= sqrt(2)', all(len <= sqrt(2) + 1e-12));

%% 9. Optional figure: p = 4 pixel numbering
P4 = make_pixel_centers(4);
figure; scatter(P4(:,1), P4(:,2), 20, 'filled'); hold on;
text(P4(:,1) + 0.02, P4(:,2), string(1:16)');
axis equal; axis([0 1 0 1]); title('Pixel stacking order, p = 4');

%% helper (local function: must stay at the end of the script)
function check(name, ok)
    if ok, fprintf('PASS: %s\n', name);
    else,  fprintf('FAIL: %s\n', name); end
end