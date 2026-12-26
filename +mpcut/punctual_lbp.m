function [LBP, info] = punctual_lbp(v, f, G, R, P)
%PUNCTUAL_LBP  Punctual LBP of every vertex (Sec. 3.3), as ComputeLocalDescriptor of mpCUT.m.
%
%   [LBP, info] = mpcut.punctual_lbp(v, f, G, R, P)
%   G from mpcut.mesh_geometry; P = multP2P(nrad, multP). For each vertex, the vertices within R
%   are projected on the tangent plane, split in rings and sectors, and the shape index of the
%   sectors is compared with that of the vertex. LBP is nv x nrad (int16). The vertices within R
%   of the mesh border get -1 and are skipped by the histograms (B15: their neighbourhood is
%   cut by the border). Runs in parallel if a pool is open.

hfun = G.hfun; normals = G.normals; main_dir = G.Umax;
nv = size(v, 1);
v_ok = vertex_close_to_border(v, f, R);             % 1 = farther than R from the border
nrad = numel(P);
pool = [];                                          % gcp is in the Parallel Computing Toolbox
if exist('gcp', 'file'), pool = gcp('nocreate'); end
nw = 1; if ~isempty(pool), nw = pool.NumWorkers; end   % only the chunk size: same output
chunk = min(20000, max(2000, ceil(nv / (4 * nw))));
nch = ceil(nv / chunk);
blocks = cell(nch, 1); nn = cell(nch, 1);
parfor b = 1:nch
    idc = (b - 1) * chunk + 1:min(b * chunk, nv);
    [pp, pd] = rangesearch(v, v(idc, :), R);
    Lb = -ones(numel(idc), nrad);
    for j = 1:numel(idc)
        iv = idc(j);
        if v_ok(iv) ~= 0
            d = meshpoint2flatdes_extended(v, R, pp{j}, pd{j}, nrad, P, main_dir(iv, :), hfun, normals(iv, :), normals);
            Lb(j, :) = computeLBPfromflatdes(d, hfun(iv), P);
        end
    end
    blocks{b} = Lb;
    nn{b} = cellfun(@numel, pp(:));
end
LBP = int16(vertcat(blocks{:}));
info.med_R = median(vertcat(nn{:}));
info.border_share = mean(v_ok == 0);
end
