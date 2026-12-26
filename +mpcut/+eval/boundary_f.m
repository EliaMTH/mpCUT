function [F, P, Rc] = boundary_f(v, f, gt, lab, tau)
%BOUNDARY_F  Boundary precision, recall and F-score with a distance tolerance (per vertex).
%
%   [F, P, Rc] = mpcut.eval.boundary_f(v, f, gt, lab, tau)
%   A border vertex is a vertex with at least one mesh neighbour (an edge of f) of another label.
%   P: share of the predicted border vertices within tau (Euclidean) of a GT border vertex;
%   Rc: share of the GT border vertices within tau of a predicted one; F = 2 P Rc / (P + Rc).
%   tau can be a vector (one value per tolerance). The paper uses tau = R/2.
%   No predicted border: P NaN, Rc = F = 0. GT with one region: all NaN.
e = unique(sort([f(:, [1 2]); f(:, [2 3]); f(:, [3 1])], 2), 'rows');
nv = size(v, 1);
bg = border_vertices(e, gt(:), nv);
bp = border_vertices(e, lab(:), nv);
nt = numel(tau);
if isempty(bg)
    P = nan(1, nt); Rc = nan(1, nt); F = nan(1, nt);
    return
end
if isempty(bp)
    P = nan(1, nt); Rc = zeros(1, nt); F = zeros(1, nt);
    return
end
[~, dpg] = knnsearch(v(bg, :), v(bp, :));
[~, dgp] = knnsearch(v(bp, :), v(bg, :));
P = arrayfun(@(t) mean(dpg <= t), tau);
Rc = arrayfun(@(t) mean(dgp <= t), tau);
F = 2 * P .* Rc ./ (P + Rc);
F(P + Rc == 0) = 0;
end

function b = border_vertices(e, lab, nv)
x = lab(e(:, 1)) ~= lab(e(:, 2));
b = false(nv, 1);
b(e(x, 1)) = true;
b(e(x, 2)) = true;
b = find(b);
end
