function G = mesh_geometry(v, f, fg, lambda_sc)
%MESH_GEOMETRY  Curvature, normals, arcs and smoothness weights.
%
%   G = mpcut.mesh_geometry(v, f, fg, lambda_sc)
%   f: all the faces (topology: arcs); fg: the faces of nonzero area (geometry).
%   Curvature: compute_curvature of toolbox_graph (Cohen-Steiner & Morvan, curvature tensor
%   smoothed over 3 rings, as fast_curv); shape index from the principal curvatures (Koenderink).
%   Arcs: the unique edges of the faces. Weights, Eq. (4): w = exp(-dH^2 / (2 lambda_sc std(dH)^2)),
%   dH = |H(u) - H(v)| with H the mean curvature (a NaN difference counts as 0).
%   G.Umax (principal direction), G.hfun (shape index), G.normals, G.Cmean, G.arcdata = [u v w],
%   G.medge (median edge length), G.area.

c = struct();
[c.Umin, c.Umax, c.Cmin, c.Cmax, c.Cmean, c.Cgauss, c.Normal] = compute_curvature(v, fg, struct('verb', 0));
G.hfun = curv2shapeindex(c);
normals = compute_normals(v, fg);
if size(normals, 1) == 3 && size(v, 1) ~= 3, normals = normals'; end
G.normals = normals;
Umax = c.Umax;
if size(Umax, 1) == 3 && size(v, 1) ~= 3, Umax = Umax'; end
G.Umax = Umax;
G.Cmean = c.Cmean(:);
E = unique(sort([f(:, 1:2); f(:, 2:3); f(:, [3 1])], 2), 'rows');
d = abs(G.Cmean(E(:, 1)) - G.Cmean(E(:, 2)));
d(isnan(d)) = 0;
w = exp(-(d .^ 2) / (2 * lambda_sc * std(d) ^ 2));
G.arcdata = [E, w];
G.medge = median(sqrt(sum((v(E(:, 1), :) - v(E(:, 2), :)) .^ 2, 2)));
G.area = compute_tr_area(v, fg);
end
