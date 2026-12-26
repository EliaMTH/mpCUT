function [qp, info] = query_points(v, fg, p)
%QUERY_POINTS  Query points (Sec. 3.2), as mpCUT.m.
%
%   [qp, info] = mpcut.query_points(v, fg, p)
%   fg: faces of nonzero area; p: parameters (R, gamma, seed, const.shift_iterations,
%   const.merge_factor).
%   1. Poisson-disk sampling with n_s = ceil(area * gamma / (pi R^2)) samples, Eq. (1)
%      (poissondisk_sampling_matlab, 'exact' mode: the radius is tuned so that the number of
%      samples is within 2% of n_s; seed p.seed).
%   2. Each sample is moved towards the valleys of the relief: plane fitted to the vertices
%      within R, move within R/2, at most 10 iterations; samples that keep moving in a cycle
%      are fixed, the others removed (find_query_points2).
%   3. Query points closer than R/10 merged (clean_messy_points).
%   4. Vertices with no query point within R get one from the initial samples
%      (AddNodesToUncoreverdAreas, fixed for vertices with no initial sample within R).
%   The console output of step 2 is captured, not printed.

R = p.R;
info.ns = ceil(compute_tr_area(v, fg) * p.gamma / (pi * R^2));
nit = p.const.shift_iterations;
seed = p.seed;
ns = info.ns;
t0 = tic;
[~, qp, qp0, sinfo] = evalc('find_query_points2(v, fg, R, nit, ns, seed)');
info.t_sample = sinfo.time;
info.t_shift = toc(t0) - sinfo.time;
info.n_samples = size(qp0, 1);
info.n_shift = size(qp, 1);
info.radius = sinfo.radius;
t0 = tic;
qp = clean_messy_points(qp, p.const.merge_factor * R);
qp = AddNodesToUncoreverdAreas(qp, v, R, qp0);
info.t_fill = toc(t0);
info.qp0 = qp0;
end
