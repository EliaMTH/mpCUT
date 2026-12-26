function T = run_shrec18(seeds, models)
%RUN_SHREC18  mpCUT on the 30 SHREC'18 models (Sec. 5), default parameters, R = 0.5.
%
%   T = run_shrec18(seeds, models)       defaults: seeds 1:3, models 1:30 (file order)
%   For each seed and model: results/shrec18/seed<s>/<name>.mat (labels, graph-cut labels, info
%   without the largest fields, metrics). A model already saved is not run again (the run can be
%   resumed). Metrics against the GT, per vertex: mIoU, mIoU_GT, ARI, NMI, VI, accuracy
%   (mpcut.eval.seg_metrics), boundary F-score with tolerance R/2 (mpcut.eval.boundary_f), and
%   the IoU of the small GT regions (< 25% of the vertices). The table of all rows goes to
%   results/shrec18/shrec18_metrics.csv. Printed: mean +- standard deviation over the seeds of
%   the means over the models; for the small regions, of the mean over all of them (pooled).
%   The only random step is the Poisson-disk sampling of the query points (seed); the rest is
%   deterministic. The GT of model <id>_t<n>.off is vLabelsGT{id}.

if nargin < 1 || isempty(seeds), seeds = 1:3; end
if nargin < 2 || isempty(models), models = 1:30; end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
P = get_paths();
L = dir(fullfile(P.shrec18_models, '*.off'));
names = sort({L.name});
G = load(P.shrec18_gt, 'vLabelsGT');
out = fullfile(P.results, 'shrec18');
R = 0.5;
small_frac = 0.25;
rows = {};
small = cell(1, numel(seeds));
for is = 1:numel(seeds)
    s = seeds(is);
    od = fullfile(out, sprintf('seed%d', s));
    if ~exist(od, 'dir'), mkdir(od); end
    for wM = models(:)'
        name = names{wM};
        fr = fullfile(od, strrep(name, '.off', '.mat'));
        if isfile(fr)
            S = load(fr, 'labels', 'info', 'm');
            labels = S.labels; info = S.info; m = S.m;
            nv = numel(labels);
        else
            [v, f] = mpcut.read_mesh(fullfile(P.shrec18_models, name));
            [labels, info] = mpcut.run(v, f, struct('R', R, 'seed', s, 'verbose', false));
            id = sscanf(name, '%d');
            gt = G.vLabelsGT{id}.gt(:);
            m = mpcut.eval.seg_metrics(gt, labels);
            m.F = mpcut.eval.boundary_f(v, f, gt, labels, R / 2);
            lab_gc = info.lab_gc;
            info = rmfield(info, {'signals', 'nodes_id', 'lab_gc'});
            save(fr, 'labels', 'lab_gc', 'info', 'm', '-v7');
            nv = size(v, 1);
        end
        sm = m.region_iou(m.region_frac < small_frac);
        small{is} = [small{is}; sm(:)];
        rows(end + 1, :) = {s, wM, string(name), nv, size(info.qp.qp, 1), m.n_gt, m.n_lab, m.miou, m.miou_gt, ...
            m.ari, m.nmi, m.vi, m.acc, m.F, mean_or_nan(sm), numel(sm), info.time.total}; %#ok<AGROW>
        fprintf('seed %d %2d %-16s mIoU %.3f mIoU_GT %.3f ARI %.3f F %.3f labels %d (%.0f s)\n', s, wM, name, m.miou, ...
            m.miou_gt, m.ari, m.F, m.n_lab, info.time.total);
    end
end
T = cell2table(rows, 'VariableNames', {'seed', 'wM', 'model', 'nv', 'nq', 'n_gt', 'n_lab', 'miou', 'miou_gt', 'ari', ...
    'nmi', 'vi', 'acc', 'F', 'small', 'n_small', 'time'});
writetable(T, fullfile(out, 'shrec18_metrics.csv'));
for k = {'miou', 'miou_gt', 'ari', 'F'}
    mm = arrayfun(@(s) mean(T.(k{1})(T.seed == s), 'omitnan'), seeds);
    fprintf('%-8s %.3f +- %.3f over %d seeds\n', k{1}, mean(mm), std(mm), numel(seeds));
end
mm = cellfun(@mean, small);
fprintf('%-8s %.3f +- %.3f over %d seeds (IoU of the %d GT regions under %.0f%% of the vertices, pooled)\n', ...
    'small', mean(mm), std(mm), numel(seeds), numel(small{1}), 100 * small_frac);
end

function x = mean_or_nan(v)
if isempty(v), x = NaN; else, x = mean(v); end
end
