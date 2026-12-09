%% Part I Deliverables (B.3)
clear; clc; rng(1);

%% Clinical scanners (p = 64, q = 32)
p = 64; q = 32;
P = make_pixels_centers(p);
[Q, D, U, sA, sB] = make_scanner_geometry(q);
m = size(Q,1);  n = p^2;
wc = [0.75, 3];                          % sharp / blurry 
names = {'sharp', 'blurry'};

% Chunked build vs Plain build
Pb = make_pixels_centers(16);
[Qb, Db, Ub, sAb, sBb] = make_scanner_geometry(12);
Aplain = make_forward(Pb, Qb, Db, 0.8);  Aplain(Aplain < 1e-6) = 0;
Achunk = build_sparse(Pb, Qb, Db, 0.8, 6);
fprintf('chunked vs plain (bench): %.2e (expect 0)\n', norm(Aplain - full(Achunk), 'fro'));

tic
Asp = cell(1,2);
for s = 1:2
    Asp{s} = build_sparse(P, Q, D, wc(s), 6);
    fprintf('%s (w=%.2f): size %s, nnz fraction = %.4f\n', names{s}, wc(s), ...
            mat2str(size(Asp{s})), nnz(Asp{s})/numel(Asp{s}));
end
fprintf('clinical build time: %.1f s\n', toc);

%% Clinical Sensitivity Maps (short corner ray, long central ray)
len = vecnorm(U, 2, 2);
mid = (Q + D)/2;
dc = vecnorm(mid - [0.5 0.5], 2, 2);
dc(len <= 0.9) = Inf;
[~, iShort] = min(len);     % short corner ray 
[~, iLong] = min(dc);     % long central ray
                     % tau-clamp

iShort, len(iShort);
Q(iShort,:), D(iShort,:);
iLong, len(iLong), mid(iLong,:);

fprintf('short ray %d: length %.3f, from (%.2f,%.2f) to (%.2f,%.2f)\n', iShort, len(iShort), Q(iShort,:), D(iShort,:));
fprintf('long  ray %d: length %.3f, midpoint (%.2f,%.2f)\n', iLong, len(iLong), (Q(iLong,:)+D(iLong,:))/2);

figure; tiledlayout(2,2);
for s = 1:2
    for r = [iShort, iLong]
        nexttile;
        imagesc(reshape(full(Asp{s}(r,:)), p, p));
        axis image; clim([0 1]); colormap(gray);
        if r == iShort, tag = 'short corner ray'; else, tag = 'long central ray'; end
        title(sprintf('%s, w=%.2f px: %s (row %d)', names{s}, wc(s), tag, r));
    end
end
colorbar;

%% Clinical Coverage Maps (A'*1)
figure; tiledlayout(1,2);
for s = 1:2
    cov = reshape(full(Asp{s}' * ones(m,1)), p, p);
    nexttile; imagesc(cov); axis image; colorbar;
    title(sprintf('coverage, %s (w=%.2f px)', names{s}, wc(s)));
    fprintf('%s coverage: min %.2f, max %.2f, corner/center = %.3f\n', names{s}, ...
            min(cov(:)), max(cov(:)), cov(1,1)/cov(p/2,p/2));
end

%% Bench Scanner (A*e_j for center & corner pixel)
pb = 16;  mb = size(Qb,1);
wb = [0.8, 2];
Ab = cell(1,2);
for s = 1:2, Ab{s} = make_forward(Pb, Qb, Db, wb(s)); end
ic = 8;
jc = 8;
ik = 1;
jk = 1;

kc = ic + (jc - 1) * pb;   % center pixel
kk = ik + (jk - 1) * pb;   % corner pixel (Top-Left Corner)
fprintf('center pixel k = %d at (%.3f, %.3f); corner pixel k = %d at (%.3f, %.3f)\n', ...
        kc, Pb(kc,:), kk, Pb(kk,:));

figure; tiledlayout(2,2);
for s = 1:2
    for k = [kc, kk]
        nexttile;
        stem(Ab{s}(:,k), '.');
        xline(144:144:mb-1, ':');
        xlabel('measurement index'); ylabel('A e_j');
        title(sprintf('%s (w=%.1f px), pixel %d', names{s}, wb(s), k));
        ylim([0 1]);
    end
end

%% Bench Scanner: mean cos between rows
for s = 1:2
    rn = sqrt(sum(Ab{s}.^2, 2));
    An = Ab{s} ./ rn;
    C  = An * An';
    fprintf('%s: max |diag(C)-1| = %.1e (expect ~0)\n', names{s}, max(abs(diag(C)-1)));
    meancos = (sum(C(:)) - mb) / (mb*(mb-1));
    fprintf('%s (w=%.1f px): mean cos = %.4f\n', names{s}, wb(s), meancos);
end

%% Phantoms
X16 = make_phantom(16, 'shepp');
X64 = make_phantom(64, 'shepp');
figure; tiledlayout(1,2);
nexttile; imagesc(X16); axis image; colormap(gray); clim([0 max(X64(:))]); title('Shepp-Logan, p = 16');
nexttile; imagesc(X64); axis image; colormap(gray); clim([0 max(X64(:))]); title('Shepp-Logan, p = 64');

%% Build A in row chunks
function As = build_sparse(P, Q, D, w, nblocks)
    m = size(Q,1);
    edges = round(linspace(0, m, nblocks+1));
    blocks = cell(nblocks,1);
    for b = 1:nblocks
        r = edges(b)+1 : edges(b+1);
        Ablk = make_forward(P, Q(r,:), D(r,:), w);
        Ablk(Ablk < 1e-6) = 0;
        blocks{b} = sparse(Ablk);
    end
    As = vertcat(blocks{:});
end