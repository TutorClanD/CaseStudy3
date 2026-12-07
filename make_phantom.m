function X = make_phantom(p, type, seed)
%MAKE_PHANTOM  Test images for ESE 105 Case Study III.
%   X = MAKE_PHANTOM(p, 'shepp') returns the p-by-p modified Shepp-Logan
%   phantom, a standard stand-in for a head slice. Row 1 is the top of the
%   image, and each pixel holds the average over its area (values in [0,1]).
%
%   X = MAKE_PHANTOM(p, 'shepp', seed) returns a randomly perturbed variant:
%   the head is shifted, rotated, and rescaled slightly, and the internal
%   features change in size and contrast. The same seed gives the same image.
%
%   X = MAKE_PHANTOM(p, 'brain') returns a real brain slice resampled to
%   p-by-p and scaled to [0,1]. It reads brain_slice.mat (any one 2-D image)
%   if that file is on the path, and otherwise the sample MRI volume mri.mat
%   that ships with MATLAB.
%
%   Stack an image into a vector with x = X(:).

if nargin < 2 || isempty(type), type = 'shepp'; end
if nargin < 3, seed = []; end
if ~(isscalar(p) && p == round(p) && p >= 1)
    error('make_phantom:p', 'p must be a positive integer.');
end

switch lower(type)
    case 'shepp'
        X = shepp(p, seed);
    case 'brain'
        X = brain(p);
    otherwise
        error('make_phantom:type', 'Unknown type ''%s''. Use ''shepp'' or ''brain''.', type);
end
end


function X = shepp(p, seed)
% Columns: intensity, semi-axis a, semi-axis b, center x0, center y0,
% angle (degrees). Coordinates span [-1,1]^2 with y pointing up.
E = [ 1     .69    .92    0     0       0
     -.8    .6624  .8740  0    -.0184   0
     -.2    .1100  .3100  .22   0     -18
     -.2    .1600  .4100 -.22   0      18
      .1    .2100  .2500  0     .35     0
      .1    .0460  .0460  0     .1      0
      .1    .0460  .0460  0    -.1      0
      .1    .0460  .0230 -.08  -.605    0
      .1    .0230  .0230  0    -.606    0
      .1    .0230  .0460  .06  -.605    0 ];

rot = 0; shift = [0 0]; scl = 1;
if ~isempty(seed)
    s = RandStream('mt19937ar', 'Seed', seed);
    rot   = 8*(2*rand(s) - 1);                    % degrees
    shift = 0.04*(2*rand(s, 1, 2) - 1);
    scl   = 1 + 0.05*(2*rand(s) - 1);
    % internal features (not skull or brain): contrast and size
    E(3:end, 1)   = E(3:end, 1)   .* (1 + 0.25*(2*rand(s, 8, 1) - 1));
    E(5:end, 2:3) = E(5:end, 2:3) .* (1 + 0.20*(2*rand(s, 6, 2) - 1));
end

ss = max(1, ceil(256/p));                         % sub-pixels per side
N  = p*ss;
c  = ((1:N) - 0.5)/N*2 - 1;
[xx, yy] = meshgrid(c, -c);                       % row 1 = top
t  = deg2rad(rot);
xg = ( cos(t)*(xx - shift(1)) + sin(t)*(yy - shift(2)))/scl;
yg = (-sin(t)*(xx - shift(1)) + cos(t)*(yy - shift(2)))/scl;

F = zeros(N);
for e = 1:size(E, 1)                              % 10 ellipses, not pixels
    ph = deg2rad(E(e, 6));
    xr =  (xg - E(e, 4))*cos(ph) + (yg - E(e, 5))*sin(ph);
    yr = -(xg - E(e, 4))*sin(ph) + (yg - E(e, 5))*cos(ph);
    in = (xr/E(e, 2)).^2 + (yr/E(e, 3)).^2 <= 1;
    F(in) = F(in) + E(e, 1);
end

% average each ss-by-ss block of sub-pixels into one pixel
X = reshape(mean(mean(reshape(F, ss, p, ss, p), 1), 3), p, p);
X = min(max(X, 0), 1);
end


function X = brain(p)
if exist('brain_slice.mat', 'file')
    S = load('brain_slice.mat');
    f = fieldnames(S);
    B = double(S.(f{1}));
    B = B(:, :, 1);
else
    try
        S = load('mri.mat', 'D');                 % sample MRI shipped with MATLAB
        B = double(S.D(:, :, 1, 15));
    catch
        error('make_phantom:brain', ...
            'No brain image found. Put brain_slice.mat (one 2-D image) on the path.');
    end
end

% crop to a centered square, scale to [0,1], and box-average to p-by-p
[r, c] = size(B);
n0 = min(r, c);
B  = B(floor((r - n0)/2) + (1:n0), floor((c - n0)/2) + (1:n0));
B  = B / max(B(:));
if n0 < p
    error('make_phantom:brain', 'The brain image (%d px) is smaller than p = %d.', n0, p);
end
idx = floor((0:n0-1)*p/n0) + 1;
R   = sparse(idx, 1:n0, 1, p, n0);
R   = spdiags(1./full(sum(R, 2)), 0, p, p) * R;   % rows average their block
X   = full(R*B*R.');
end
