function S = choose_measurements(A, m)
nr = sqrt(sum(A.^2, 2));          % row norms
An = A ./ nr;                     % unit-length rows
C  = An * An';                    % C(i,k) = cos(theta_ik), overlap of candidates i and k
S = zeros(m, 1);
[~, S(1)] = max(nr);              % start with the strongest row
worst = C(:, S(1));               % largest cos of each candidate with any chosen row
for k = 2:m
    score = 1 - worst;
    score(S(1:k-1)) = -Inf;       % never pick a row twice
    [~, S(k)] = max(score);       % least overlap with everything chosen so far
    worst = max(worst, C(:, S(k)));
end
end