function P = make_pixels_centers(p)
[I, J] = ndgrid(1:p, 1:p);

xc = (J-0.5)/p;
yc = 1 - (I-0.5)/p;

P = [xc(:), yc(:)];
end
