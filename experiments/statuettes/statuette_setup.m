function S = statuette_setup()
%STATUETTE_SETUP  The two statuettes of Fig. 9 and their parameters (Table 1 of the revised paper).
%   Nefertiti: R, lambda and lambda_sc of the paper (nefertiti_setup2.mat of the submitted code),
%   15 k-means centroids as cores. Woman praying: R, lambda and lambda_sc of the paper
%   (wp_setupDEF.mat), default lattice (multP 8 instead of 3), so that hair, braid and robe take
%   one label (study of 25/12). The rest as the default of the revision (mpcut.default_params).
S = struct('name', {'nefertiti', 'woman_praying'}, 'file', {'nefertiti_500ptsA_ori.ply', 'wp.ply'}, ...
    'params', {struct('R', 0.3, 'multP', 8, 'lambda', 0.75, 'lambda_sc', 0.75, 'ncores', 15), ...
               struct('R', 0.03, 'multP', 8, 'lambda', 0.4, 'lambda_sc', 1)});
end
