function [S, info] = poissondisk_sampling_matlab(V, F, target, opts)
%POISSONDISK_SAMPLING_MATLAB Poisson-disk sampling of a triangle mesh.
%
%   [S, info] = POISSONDISK_SAMPLING_MATLAB(V, F, target)
%   [S, info] = POISSONDISK_SAMPLING_MATLAB(V, F, target, opts)
%
%   MATLAB replacement of the MeshLab-based poissondisk_sampling of the
%   submitted code, used by mpCUT to initialise the query points
%   (find_query_points2). Samples are chosen by Poisson-disk pruning: a set
%   of candidates is visited in random order and a candidate is accepted if
%   no accepted sample lies within distance r (Euclidean, as in MeshLab).
%   With opts.radius_mode = 'exact', r is tuned so that the number of
%   samples matches target.
%
%   Inputs
%     V       nv-by-3 vertex coordinates.
%     F       nf-by-3 triangle vertex indices (1-based).
%     target  requested number of samples (n_s, Eq. (1) of the paper). Can
%             be empty when opts.radius is given.
%     opts    struct with optional fields (defaults in brackets):
%       candidates       'surface' ['surface']: uniform, area-weighted
%                        random points on the triangles (MeshLab Montecarlo
%                        step); 'vertices': the mesh vertices (MeshLab "base
%                        mesh subsampling"), so that samples are vertices.
%       montecarlo_rate  candidates per requested sample in 'surface' mode
%                        [20, MeshLab default].
%       radius           Poisson-disk radius; if empty it is set according
%                        to radius_mode [].
%       radius_mode      'exact' ['exact'], the only mode: the radius is
%                        tuned until the number of samples is within tol
%                        of target.
%       tol              relative tolerance on the number of samples [0.02].
%       max_iter         maximum number of radius updates [30].
%       seed             seed of the private random stream [0]. The global
%                        random number generator is not used nor modified.
%
%   Outputs
%     S     m-by-3 sample coordinates.
%     info  struct with fields radius, n_samples, target, iterations,
%           candidates, n_candidates, idx (indices of the samples among the
%           candidates: vertex indices in 'vertices' mode), area, seed, time.

if nargin < 3
    target = [];
end
if nargin < 4 || isempty(opts)
    opts = struct();
end
opts = set_defaults(opts);

if size(V, 2) ~= 3 || size(F, 2) ~= 3
    error('poissondisk_sampling_matlab:input', 'V and F must be n-by-3 arrays.');
end
if isempty(opts.radius) && isempty(target)
    error('poissondisk_sampling_matlab:input', 'Provide target or opts.radius.');
end

t_start = tic;
stream = RandStream('mt19937ar', 'Seed', opts.seed);
V = double(V);
F = double(F);
face_area = triangle_areas(V, F);
A = sum(face_area);

% Number of samples that sizes the candidate set and the starting radius
if isempty(target)
    n_ref = A / (0.7 * pi * opts.radius^2);
else
    n_ref = target;
end

% Candidates, visited in random order
switch lower(opts.candidates)
    case 'surface'
        n_cand = max(1, round(opts.montecarlo_rate * n_ref));
        C = sample_surface(V, F, face_area, n_cand, stream);
    case 'vertices'
        C = V;
    otherwise
        error('poissondisk_sampling_matlab:candidates', ...
            'Unknown candidates mode ''%s''.', opts.candidates);
end
order = randperm(stream, size(C, 1));
searcher = createns(C, 'NSMethod', 'kdtree');

% Radius and pruning
% Starting radius of the search: n_ref disks of radius r0 cover 70% of the
% area. It only sets where the search starts, but the samples depend on it,
% so it must not change.
r0 = sqrt(A / (0.7 * pi * n_ref));
if ~isempty(opts.radius)
    r = opts.radius;
    idx = greedy_pruning(C, searcher, order, r);
    n_iter = 1;
else
    switch lower(opts.radius_mode)
        case 'exact'
            [idx, r, n_iter] = tune_radius(C, searcher, order, target, ...
                r0, opts.tol, opts.max_iter);
        otherwise
            error('poissondisk_sampling_matlab:radius_mode', ...
                'Unknown radius mode ''%s''.', opts.radius_mode);
    end
end

S = C(idx, :);
info = struct('radius', r, 'n_samples', numel(idx), 'target', target, ...
    'iterations', n_iter, 'candidates', lower(opts.candidates), ...
    'n_candidates', size(C, 1), 'idx', idx, 'area', A, ...
    'seed', opts.seed, 'time', toc(t_start));
end

%%
function idx = greedy_pruning(C, searcher, order, r)
% Visit the candidates in the given order; a candidate is accepted if no
% previously accepted sample removed it. Each accepted sample removes all
% the candidates within distance r (itself included), so accepted samples
% are pairwise farther than r.
% The neighbours are searched by blocks: the candidates of the next block
% of the order that are still alive get their neighbours in one rangesearch
% call, then they are visited in order. A neighbour list does not depend on
% which candidates are alive, so the samples are the same as with one call
% per accepted sample (the cost of a call grows with the number of
% candidates, so one call per sample is quadratic overall).
n = size(C, 1);
alive = true(n, 1);
idx = zeros(n, 1);
m = 0;
block = 20000;
for b = 1:block:n
    ob = order(b:min(b + block - 1, n));
    ob = ob(alive(ob));
    if isempty(ob)
        continue
    end
    nb = rangesearch(searcher, C(ob, :), r);
    for k = 1:numel(ob)
        i = ob(k);
        if alive(i)
            m = m + 1;
            idx(m) = i;
            alive(nb{k}) = false;
        end
    end
end
idx = idx(1:m);
end

%%
function [best_idx, best_r, it] = tune_radius(C, searcher, order, target, r, tol, max_iter)
% Tune r so that the number of samples is within tol of target. The number
% of samples decreases roughly as r^-2: r is updated with this model and,
% once a bracket [r_lo, r_hi] is known (too many / too few samples), the
% update is safeguarded by bisection. Candidates and order are fixed, so
% the result only depends on the seed.
r_lo = 0;      % largest radius giving too many samples
r_hi = Inf;    % smallest radius giving too few samples
best_idx = [];
best_err = Inf;
best_r = r;
for it = 1:max_iter
    idx = greedy_pruning(C, searcher, order, r);
    m = numel(idx);
    err = abs(m - target) / target;
    if err < best_err
        best_idx = idx;
        best_err = err;
        best_r = r;
    end
    if err <= tol
        return
    end
    if m > target
        r_lo = max(r_lo, r);
    else
        r_hi = min(r_hi, r);
    end
    r_new = r * sqrt(m / target);
    if r_new <= r_lo || r_new >= r_hi
        r_new = (r_lo + r_hi) / 2;
    end
    r = r_new;
end
warning('poissondisk_sampling_matlab:tolerance', ...
    'Target of %d samples not reached within %.1f%%: best %d samples (r = %g).', ...
    target, 100 * tol, numel(best_idx), best_r);
end

%%
function P = sample_surface(V, F, face_area, n, stream)
% Uniform random points on the surface: faces drawn with probability
% proportional to their area, points uniform inside each triangle.
fi = randsample(stream, size(F, 1), n, true, face_area);
fi = fi(:);
s = sqrt(rand(stream, n, 1));
t = rand(stream, n, 1);
P = (1 - s) .* V(F(fi, 1), :) ...
    + (s .* (1 - t)) .* V(F(fi, 2), :) ...
    + (s .* t) .* V(F(fi, 3), :);
end

%%
function a = triangle_areas(V, F)
a = 0.5 * vecnorm(cross(V(F(:, 2), :) - V(F(:, 1), :), ...
    V(F(:, 3), :) - V(F(:, 1), :), 2), 2, 2);
end

%%
function opts = set_defaults(opts)
defaults = struct('candidates', 'surface', 'montecarlo_rate', 20, ...
    'radius', [], 'radius_mode', 'exact', 'tol', 0.02, 'max_iter', 30, ...
    'seed', 0);
unknown = setdiff(fieldnames(opts), fieldnames(defaults));
if ~isempty(unknown)
    error('poissondisk_sampling_matlab:opts', 'Unknown option(s): %s.', ...
        strjoin(unknown(:)', ', '));
end
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(opts, names{k})
        opts.(names{k}) = defaults.(names{k});
    end
end
end
