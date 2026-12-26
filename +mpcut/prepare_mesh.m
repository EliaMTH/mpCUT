function M = prepare_mesh(v, f, flip)
%PREPARE_MESH  Mesh cleaning before mpCUT (no change on a clean mesh).
%
%   M = mpcut.prepare_mesh(v, f, flip)
%   - only the xyz columns of v (some files carry xyz + RGB, A10);
%   - vertices with the same coordinates welded (at distance 0 the punctual LBP has no ring);
%   - faces repeated with the same vertices removed with all their copies (two coincident
%     triangles with opposite winding), faces with a repeated index removed;
%   - vertices used by no face removed (their normal is NaN, A7);
%   - optionally, the orientation of the faces reversed;
%   - faces of zero area kept for the topology (arcs, border, post-processing) and left out of
%     the geometry (normals, curvature, sampling; their normal is 0/0, A9): M.fg.
%   M.v, M.f, M.fg, and M.info: counts, M.info.map (input vertex -> vertex of M, 0 if removed),
%   M.info.keep (input vertices that have a vertex in M), M.info.face_keep (input index of each
%   face of M.f, for data given per face).

if nargin < 3, flip = false; end
v = double(v(:, 1:3));
f = double(f);
if size(f, 2) ~= 3 && size(f, 1) == 3, f = f'; end
nv0 = size(v, 1);
I = struct('nv0', nv0, 'nf0', size(f, 1));
% welding
[vu, iu, iw] = unique(v, 'rows', 'stable');
I.nweld = nv0 - size(vu, 1);
map = iw(:);
v = vu;
f = reshape(iw(f), size(f));
% repeated faces
[~, ~, ic] = unique(sort(f, 2), 'rows');
cnt = accumarray(ic, 1);
dup = cnt(ic) > 1;
I.ndup = nnz(dup);
f = f(~dup, :);
fk = find(~dup);
rep = f(:, 1) == f(:, 2) | f(:, 2) == f(:, 3) | f(:, 1) == f(:, 3);
I.nrep = nnz(rep);
f = f(~rep, :);
fk = fk(~rep);
% unused vertices
used = false(size(v, 1), 1);
used(f(:)) = true;
I.nunref = nnz(~used);
m2 = zeros(size(v, 1), 1);
m2(used) = 1:nnz(used);
v = v(used, :);
f = m2(f);
map = m2(map);
I.flipped = logical(flip);
if I.flipped, f = f(:, [1 3 2]); end
% faces of zero area
cr = cross(v(f(:, 2), :) - v(f(:, 1), :), v(f(:, 3), :) - v(f(:, 2), :));
deg = sqrt(sum(cr .^ 2, 2)) == 0;
I.ndeg = nnz(deg);
I.map = map;
I.face_keep = fk;                        % input index of each face of M.f
I.keep = map > 0;
I.first_copy = iu;                       % input index of each welded vertex (before removals)
M = struct('v', v, 'f', f, 'fg', f(~deg, :), 'info', I);
end
