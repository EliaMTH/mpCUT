function T = run_labeled_facets(surfs)
%RUN_LABELED_FACETS  mpCUT on the 89 surfaces of Labeled Facets (cited in the paper), binary evaluation.
%
%   T = run_labeled_facets(surfs)        default: 1:89
%   R = 10 x the median edge length of the cleaned surface (about 400 vertices within R, as on
%   SHREC'18); surface_25 is flipped (its normals point inwards); seed 1. The GT is given per
%   face (facet_label, 1 = texture) and moved to the vertices as in the paper code (each vertex
%   takes the label of the last face that uses it). Each label goes to the GT class it overlaps
%   most (mpcut.eval.binary_metrics). Output: results/labeled_facets/surface_<k>.mat and
%   results/labeled_facets/lf_metrics.csv. Surfaces with one GT class only get accuracy 1 for
%   any labelling, so the summary printed at the end (Table 5 of the paper) is over the surfaces
%   where each class covers at least 1% of the vertices.

if nargin < 1 || isempty(surfs), surfs = 1:89; end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
P = get_paths();
out = fullfile(P.results, 'labeled_facets');
if ~exist(out, 'dir'), mkdir(out); end
rows = {};
for k = surfs(:)'
    S = load(fullfile(P.labeled_facets, sprintf('surface_%d.mat', k)), 'vertex', 'face', 'facet_label');
    flip = k == 25;
    M = mpcut.prepare_mesh(S.vertex, S.face, flip);
    E = unique(sort([M.f(:, 1:2); M.f(:, 2:3); M.f(:, [3 1])], 2), 'rows');
    R = 10 * median(sqrt(sum((M.v(E(:, 1), :) - M.v(E(:, 2), :)) .^ 2, 2)));
    [~, info] = mpcut.run(S.vertex, S.face, struct('R', R, 'flip', flip, 'seed', 1, 'verbose', false));
    gl = double(S.facet_label(:));
    gl = gl(M.info.face_keep);
    gt = zeros(size(M.v, 1), 1);
    for j = 1:size(M.f, 1)
        gt(M.f(j, :)) = gl(j);
    end
    lab = info.labels_mesh;
    m = mpcut.eval.binary_metrics(lab, gt);
    info = rmfield(info, {'signals', 'nodes_id'});
    save(fullfile(out, sprintf('surface_%d.mat', k)), 'lab', 'gt', 'info', 'm', 'R', '-v7');
    rows(end + 1, :) = {k, size(M.v, 1), R, size(info.qp.qp, 1), numel(unique(lab)), mean(gt), m.acc, m.prec, m.rec, ...
        m.f1, m.iou_t, m.iou_n, m.miou, info.time.total}; %#ok<AGROW>
    fprintf('surface_%-3d F1 %.3f mIoU %.3f labels %d (%.0f s)\n', k, m.f1, m.miou, numel(unique(lab)), info.time.total);
end
T = cell2table(rows, 'VariableNames', {'k', 'nv', 'R', 'nq', 'n_lab', 'tex_frac', 'acc', 'prec', 'rec', 'f1', 'iou_t', ...
    'iou_n', 'miou', 'time'});
writetable(T, fullfile(out, 'lf_metrics.csv'));
% Table 5 of the paper: mean over the surfaces where each class covers at least 1% of the vertices
% (51 of the 89); precision 0 where the GT has texture and no label goes to texture
two = T.tex_frac >= 0.01 & T.tex_frac <= 0.99;
prec0 = T.prec;
prec0(isnan(prec0) & T.tex_frac > 0) = 0;
fprintf('surfaces where each class covers at least 1%% of the vertices: %d (51 in the paper)\n', nnz(two));
fprintf('  precision %.1f, recall %.1f, F1 %.1f, mIoU %.1f (%%, as Table 5)\n', 100 * mean(prec0(two), 'omitnan'), ...
    100 * mean(T.rec(two), 'omitnan'), 100 * mean(T.f1(two), 'omitnan'), 100 * mean(T.miou(two), 'omitnan'));
end
