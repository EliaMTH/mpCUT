function v_tooclosetoboundary = vertex_close_to_border(v, f, R)
%VERTEX_CLOSE_TO_BORDER  find_vertex_close_to_border (geom_io_util) with bounded memory.
%
%   Same output: 0 for the vertices within distance R of a border vertex, 1 otherwise. The
%   original calls rangesearch for all border vertices at once and concatenates the neighbour
%   lists: on fragmented labels (tens of thousands of border vertices) this takes several GB.
%   Here the border vertices are processed in blocks against one KD-tree; the union of the
%   neighbour sets, and so the result, is the same.

fadiac = tri_adiac_cell(v, f);
fidx_reg = ones(1, length(f)); % 0 = border
for j = 1:numel(fadiac)
    if numel(fadiac{j}) == 2
        fidx_reg(j) = 0;
    end
end
borderface = f(fidx_reg == 0, :);
vbidx = unique(borderface(:));

v_tooclosetoboundary = ones(1, length(v));
if isempty(vbidx)
    return
end
ns = KDTreeSearcher(v);
block = 2000;
for b = 1:block:numel(vbidx)
    q = vbidx(b:min(b + block - 1, numel(vbidx)));
    pp_idx = rangesearch(ns, v(q, :), R);
    v_tooclosetoboundary(horzcat(pp_idx{:})) = 0;
end
end
