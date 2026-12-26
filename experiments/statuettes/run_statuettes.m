function run_statuettes(seed)
%RUN_STATUETTES  mpCUT on the two statuettes of Fig. 9 (no ground truth).
%
%   run_statuettes(seed)                 default seed 1
%   Parameters of each statuette (statuette_setup, Table 1 of the revised paper): Nefertiti R 0.3,
%   lambda 0.75, lambda_sc 0.75, 15 k-means centroids as cores; Woman praying (WP) R 0.03,
%   lambda 0.4, lambda_sc 1. The rest as the default of the revision (multP 8, 10 cores for WP,
%   alpha-expansion in index order, MATLAB Poisson-disk sampling).
%   Output: results/statuettes/<name>.mat (labels, info), with the time of each step.

if nargin < 1 || isempty(seed), seed = 1; end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
P = get_paths();
out = fullfile(P.results, 'statuettes');
if ~exist(out, 'dir'), mkdir(out); end
S = statuette_setup();
for i = 1:numel(S)
    [v, f] = mpcut.read_mesh(fullfile(P.statuettes, S(i).file));
    p = S(i).params;
    p.seed = seed;
    [labels, info] = mpcut.run(v, f, p);
    info = rmfield(info, {'signals', 'nodes_id'});
    save(fullfile(out, [S(i).name '.mat']), 'labels', 'info', '-v7');
    t = info.time;
    fprintf('%s: %d vertices, %d query points, %d labels | times (s): mesh %.0f, geometry %.0f, LBP %.0f, query points %.0f, descriptors %.0f, cores %.0f, graph-cut %.0f, post-processing %.0f, total %.0f\n', ...
        S(i).name, size(v, 1), size(info.qp.qp, 1), numel(unique(labels)), t.mesh, t.geometry, t.lbp, t.query_points, ...
        t.descriptors, t.cores, t.graphcut, t.postprocess, t.total);
end
end
