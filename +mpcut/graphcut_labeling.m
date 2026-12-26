function [lab, info] = graphcut_labeling(X, C, nid, arcdata, nv, p)
%GRAPHCUT_LABELING  Labels of the vertices by graph-cut (Sec. 3.5, Eq. (4)).
%
%   [lab, info] = mpcut.graphcut_labeling(X, C, nid, arcdata, nv, p)
%   X: query point descriptors; C: cores (columns); nid: vertex -> query point; arcdata = [u v w].
%   Data term: Bhattacharyya distance sqrt(1 - sum(sqrt(p.*q))) between the descriptor of the
%   query point of the vertex and each core (histograms normalized to unit sum), times
%   p.lambda. Smoothness: Potts, weighted by the arc weights w. Start: each vertex takes the
%   core closest to its query point. Optimization: alpha-expansion (GCMex), the labels expanded
%   one at a time in index order, cycles repeated while the energy decreases (as
%   start_expansion of GCoptimization, but with a fixed order instead of a random one, so that
%   the result is reproducible).

dc = datacost(X, C);
vdc = dc(nid, :);
[~, v0] = min(dc, [], 2);
v0 = v0(nid);
adj = sparse(arcdata(:, 1), arcdata(:, 2), arcdata(:, 3), nv, nv);
vss = adj + adj';
nfl = size(C, 2);
V = ones(nfl) - eye(nfl);
gch = GraphCut('open', (vdc') * p.lambda, V, vss);
cleanup = onCleanup(@() GraphCut('close', gch));
gch = GraphCut('set', gch, v0 - 1);
[gch, se, de] = GraphCut('energy', gch);
e_new = double(se + de);
e_old = (e_new + 1) * 10;                           % as GCoptimization (Bagon's initial value)
ncyc = 0;
while e_old > e_new && ncyc < p.const.max_cycles
    e_old = e_new;
    for a = 1:nfl
        gch = GraphCut('expand', gch, [], a - 1);
    end
    [gch, se, de] = GraphCut('energy', gch);
    e_new = double(se + de);
    ncyc = ncyc + 1;
end
[gch, l] = GraphCut('get', gch);
lab = double(l(:)) + 1;
info.energy = e_new;
info.cycles = ncyc;
info.v0 = v0;
end

function D = datacost(signals, C)
P = signals ./ sum(signals, 1);
Q = C ./ sum(C, 1);
D = zeros(size(P, 2), size(Q, 2));
for j = 1:size(Q, 2)
    D(:, j) = real(sqrt(1 - sum(sqrt(P .* Q(:, j)), 1)))';
end
end
