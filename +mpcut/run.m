function [labels, info] = run(v, f, params)
%RUN  mpCUT: unsupervised segmentation of a triangle mesh into regions with the same relief pattern.
%
%   [labels, info] = mpcut.run(v, f, params)
%   v       nv x 3 vertex coordinates
%   f       nf x 3 faces (1-based vertex indices)
%   params  struct with the fields to change from mpcut.default_params(); R is required
%   labels  nv x 1 label of each input vertex (0 for the vertices used by no face). Labels are
%           core indices: two regions with the same label have the same pattern.
%   info    parameters, counts, intermediate results and times of each step:
%           info.params, info.mesh, info.qp, info.signals (descriptors of the query points),
%           info.nodes_id (vertex -> query point), info.cores, info.lab_gc (labels before the
%           post-processing, on info.mesh.v), info.energy, info.time
%
%   Steps: mesh cleaning, curvature and smoothness weights, punctual LBP, query points,
%   mpLBP histograms, cores (k-means centroids), graph-cut (alpha-expansion with the labels in
%   index order), post-processing. Needs GCMex (third_party/GCMex) and setup_mpcut.

p = check_params(params);
t_all = tic;
say = @(varargin) p.verbose && fprintf(varargin{:});

% 1. mesh
t0 = tic;
M = mpcut.prepare_mesh(v, f, p.flip);
info.mesh = M.info;
info.time.mesh = toc(t0);
say('mesh: %d -> %d vertices, %d faces (%d of zero area), welded %d, repeated faces %d, unused vertices %d\n', ...
    M.info.nv0, size(M.v, 1), size(M.f, 1), M.info.ndeg, M.info.nweld, M.info.ndup + M.info.nrep, M.info.nunref);

% 2. curvature, normals, arcs and smoothness weights
t0 = tic;
Gm = mpcut.mesh_geometry(M.v, M.f, M.fg, p.lambda_sc);
info.time.geometry = toc(t0);

% 3. punctual LBP of every vertex
t0 = tic;
P = multP2P(p.nrad, p.multP);
[LBP, linfo] = mpcut.punctual_lbp(M.v, M.f, Gm, p.R, P);
info.lbp = linfo;
info.time.lbp = toc(t0);
say('punctual LBP: median %.0f vertices within R, %.1f%% of the vertices within R of the border (%.0f s)\n', ...
    linfo.med_R, 100 * linfo.border_share, info.time.lbp);

% 4. query points
t0 = tic;
[qp, qinfo] = mpcut.query_points(M.v, M.fg, p);
info.qp = qinfo;
info.time.query_points = toc(t0);
say('query points: n_s %d, samples %d, after the shift %d, final %d (%.0f s)\n', qinfo.ns, qinfo.n_samples, ...
    qinfo.n_shift, size(qp, 1), info.time.query_points);

% 5. mpLBP histograms of the query points, vertex -> query point
t0 = tic;
[X, qp, nid, dinfo] = mpcut.descriptors(LBP, M.v, qp, p.R, P, p.const.hist_factor);
info.qp.qp = qp;
info.signals = X;
info.nodes_id = nid;
info.qp.n_dropped = dinfo.n_dropped;
info.qp.n_uncovered = dinfo.n_uncovered;
info.time.descriptors = toc(t0);

% 6. cores
t0 = tic;
K = mpcut.find_cores(X, p.ncores);
info.cores = K;
info.time.cores = toc(t0);

% 7. graph-cut
t0 = tic;
[lab_gc, ginfo] = mpcut.graphcut_labeling(X, K.Cent, nid, Gm.arcdata, size(M.v, 1), p);
info.lab_gc = lab_gc;
info.energy = ginfo.energy;
info.cycles = ginfo.cycles;
info.time.graphcut = toc(t0);
say('graph-cut: %d labels, energy %.2f, %d cycles (%.0f s)\n', numel(unique(lab_gc)), ginfo.energy, ginfo.cycles, ...
    info.time.graphcut);

% 8. post-processing
t0 = tic;
lab = mpcut.postprocess(M.v, M.f, lab_gc, Gm.arcdata, K.Cent, p.R, p.validity, p.area_factor);
info.time.postprocess = toc(t0);
say('post-processing: %d labels (%.0f s)\n', numel(unique(lab)), info.time.postprocess);

% labels of the input vertices
labels = zeros(size(v, 1), 1);
labels(M.info.keep) = lab(M.info.map(M.info.keep));
info.labels_mesh = lab(:);
info.params = p;
info.time.total = toc(t_all);
say('mpCUT done in %.0f s\n', info.time.total);
end

function p = check_params(params)
p = mpcut.default_params();
if nargin < 1 || isempty(params), params = struct(); end
fn = fieldnames(params);
for i = 1:numel(fn)
    if strcmp(fn{i}, 'const')
        cf = fieldnames(params.const);
        for j = 1:numel(cf)
            assert(isfield(p.const, cf{j}), 'mpcut:params', 'unknown constant const.%s', cf{j});
            p.const.(cf{j}) = params.const.(cf{j});
        end
    else
        assert(isfield(p, fn{i}), 'mpcut:params', 'unknown parameter %s', fn{i});
        p.(fn{i}) = params.(fn{i});
    end
end
assert(~isempty(p.R) && isscalar(p.R) && p.R > 0, 'mpcut:params', 'params.R (radius of the descriptor) is required');
end
