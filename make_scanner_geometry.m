function [Q, D, U, sideA, sideB] = make_scanner_geometry(q)
% ---- positions along a side ----
t = ((1:q)' - 0.5)/q;

% ---- the four sides, each q-by-2 ----
sides = cell(4,1);
sides{1} = [t, zeros(q,1)];
sides{2} = [ones(q,1), t];
sides{3} = [t, ones(q,1)];
sides{4} = [zeros(q,1), t];

% ---- 6 unordered pairs of different sides ----
pairs = nchoosek(1:4, 2);
nPairs = size(pairs, 1);

% ---- one block per side-pair ----
Qc = cell(nPairs,1);  Dc = cell(nPairs,1);
Ac = cell(nPairs,1);  Bc = cell(nPairs,1);

[ia, ib] = ndgrid(1:q, 1:q);

for r = 1:nPairs
    a = pairs(r,1);  b = pairs(r,2);

    % all q*q (source index, detector index) combinations
    Qc{r} = sides{a}(ia(:), :);
    Dc{r} = sides{b}(ib(:), :);
    Ac{r} = a*ones(q^2,1);
    Bc{r} = b*ones(q^2,1);
end

% ---- stack the blocks and form U ----
Q = cat(1, Qc{:});
D = cat(1, Dc{:});
sideA = cat(1, Ac{:});
sideB = cat(1, Bc{:});
U = D - Q;
end