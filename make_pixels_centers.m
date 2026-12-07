function P = make_pixels_centers(p)
% MAKE_PIXEL_CENTERS  Centers of the pixels of a p-by-p image, in the unit square.
%   P is n-by-2 (n = p^2). Row k is the center of the pixel at entry k of X(:).
[I, J] = ndgrid(1:p, 1:p);

xc = (J-0.5)/p;

yc = 1 - (I-0.5)/p;

P = [xc(:), yc(:)];
end