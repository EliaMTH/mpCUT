function K = find_cores(X, ncores)
%FIND_CORES  Cores: the k-means centroids of the query point descriptors (Sec. 3.4).
%
%   K = mpcut.find_cores(X, ncores)
%   X: one descriptor per column. k-means (Euclidean, MATLAB kmeans) with ncores centroids and a
%   deterministic seeding, as FurthestSignalsdbhat of FindCoresSpClustv1.m: the first seed is
%   one of the two descriptors farthest apart in Bhattacharyya distance (the smallest
%   coefficient sum(sqrt(p.*q)), first in column order); each next seed is the descriptor
%   farthest, in Euclidean distance, from the seeds already chosen.
%   K.km (cluster of each query point), K.Cent (one core per column), K.Dc (Bhattacharyya
%   distance between the cores), K.seeds.

n = size(X, 2);
Q = sqrt(X ./ sum(X, 1));
best = Inf; li = 0;
bs = max(100, floor(1e8 / n));                 % n x bs coefficients per block (<= 800 MB)
for b = 1:bs:n
    cols = b:min(b + bs - 1, n);
    B = Q' * Q(:, cols);
    B(sub2ind(size(B), cols, 1:numel(cols))) = Inf;
    [m, i] = min(B(:));
    if m < best, best = m; li = (cols(1) - 1) * n + i; end
end
r = mod(li - 1, n) + 1;
nk = min(ncores, n);
idx = farthest_from(X', nk, r);
[km, Cent] = kmeans(X', nk, 'start', X(:, idx)');
K = struct('km', km, 'Cent', Cent', 'Dc', pdist_bhat(Cent', Cent'), 'seeds', idx);
end

function idxs = farthest_from(sigs, n_sigs, r)
idxs = zeros(1, n_sigs);
idxs(1) = r;
lastsig = sigs(idxs(1), :);
mindist2 = inf(size(sigs, 1), 1);
for j = 2:n_sigs
    dX = bsxfun(@minus, sigs, lastsig);
    dist2 = sum(dX.^2, 2);
    mindist2 = min(dist2, mindist2);
    [~, idxs(j)] = max(mindist2);
    lastsig = sigs(idxs(j), :);
end
end

function D = pdist_bhat(A, B)
A = A ./ sum(A, 1); B = B ./ sum(B, 1);
D = real(sqrt(1 - sqrt(A)' * sqrt(B)));
D(1:size(D, 1) + 1:end) = 0;
end
