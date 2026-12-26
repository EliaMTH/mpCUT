function [X, qp, nid, info] = descriptors(LBP, v, qp, R, P, hist_factor)
%DESCRIPTORS  mpLBP histograms of the query points and vertex -> query point (Sec. 3.3).
%
%   [X, qp, nid, info] = mpcut.descriptors(LBP, v, qp, R, P, hist_factor)
%   X(:, i): histogram of the punctual LBP of the vertices within hist_factor * R (2R) of query
%   point i, one histogram of P(k) + 1 bins per ring, rings side by side, each divided by the
%   number of described vertices (as ComputeMPLBP of mpCUT.m). Query points with no described
%   vertex within 2R are dropped (B2). nid(u): the query point within R of vertex u, as
%   qpnodesIdentityFinder; a vertex with none takes the nearest query point.

X = histos(LBP, v, qp, hist_factor * R, P);
bad = any(~isfinite(X), 1);
info.n_dropped = nnz(bad);
X = X(:, ~bad);
qp = qp(~bad, :);
nid = qpnodesIdentityFinder(v, qp, R);
info.n_uncovered = nnz(nid == 0);
if info.n_uncovered > 0
    nid(nid == 0) = knnsearch(qp, v(nid == 0, :));
end
nid = nid(:);
end

function X = histos(LBP, v, centers, rad, P)
% Vectorized with a sparse product, per block of centres (same result as the loop of mpCUT.m).
nv = size(v, 1);
nrad = numel(P);
nb = sum(P + 1);
off = [0, cumsum(P(1:end - 1) + 1)];
valid = LBP(:, 1) ~= -1;
r = repmat((1:nv)', 1, nrad);
c = double(LBP) + 1 + off;
H = sparse(r(valid, :), c(valid, :), 1, nv, nb);
vd = double(valid);
nq = size(centers, 1);
bs = 4000;
if nq > 100000, bs = 20000; end
nbk = ceil(nq / bs);
Xb = cell(1, nbk);
parfor b = 1:nbk
    Xb{b} = histo_block(v, centers((b - 1) * bs + 1:min(b * bs, nq), :), rad, H, vd);
end
X = [Xb{:}];
end

function X = histo_block(v, cb, rad, H, vd)
nbh = rangesearch(v, cb, rad);
len = cellfun(@numel, nbh);
I = repelem((1:numel(nbh))', len(:));
J = [nbh{:}]';
A = sparse(I, J, 1, numel(nbh), size(v, 1));
Cn = full(A * H);
nf = A * vd;
X = (Cn ./ nf)';
end
