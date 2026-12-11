function X1 = add_anomaly(X0, c, r, a)
%ADD_ANOMALY  Add a disk of contrast a, center c in [0,1]^2, radius r pixels.
p = size(X0, 1);
[J, I] = meshgrid(1:p, 1:p);     % I = row index, J = column index
cx = (J - 0.5)/p;                % pixel-center x, same as P
cy = 1 - (I - 0.5)/p;            % pixel-center y (row 1 = top)
inside = (cx - c(1)).^2 + (cy - c(2)).^2 <= (r/p)^2;
X1 = X0 + a*inside;
end

