function [v, f] = read_mesh(fname)
%READ_MESH  Reads a triangle mesh (OFF, PLY, OBJ, ...), as the paper code (read_mesh2).
%
%   [v, f] = mpcut.read_mesh(fname)
%   v: nv x 3, f: nf x 3 (1-based). OFF files written by MeshProc are recognised.
[v, f] = read_mesh2(fname);
if size(v, 2) ~= 3 && size(v, 1) == 3, v = v'; end
if size(f, 2) ~= 3 && size(f, 1) == 3, f = f'; end
end
