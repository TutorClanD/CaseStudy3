function A = make_forward(P, Q, D, w)
% MAKE_FORWARD  m-by-n sensitivity matrix, A_ij = exp(-dist_ij^2 / (2 w^2)).
%   P: n-by-2 pixel centers, Q, D: m-by-2 sources/detectors,
%   w: blur width in PIXELS.
    n = size(P,1);
    p = round(sqrt(n));
    wu = w/p;

    U = D - Q; 
    c = sum(Q.*U,2);

    num = U*P' - c;
    tau = min(1, max(0, num./sum(U.^2,2)));

    cx = tau.*U(:,1) + Q(:,1);                % x-coordinates
    cy = tau.*U(:,2) + Q(:,2);                % y-coordinates

    dist2 = (P(:,1)' - cx).^2 + (P(:,2)' - cy).^2;
    A = exp(-dist2/(2*(wu^2)));
end