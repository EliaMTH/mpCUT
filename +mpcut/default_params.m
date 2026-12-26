function p = default_params()
%DEFAULT_PARAMS  All the parameters of mpCUT, with their default values.
%
%   p = mpcut.default_params()
%   Tunable parameters are top-level fields; constants fixed in the method are in p.const.
%   Constants tied to R are stored as factors of R, so they follow R when it changes.
%   mpcut.run(v, f, params) completes params with these defaults and stops on unknown fields.

% --- scale -------------------------------------------------------------------------------------
p.R = [];                % radius of the punctual descriptor (mesh units); required, no default
                         % (SHREC'18: 0.5, about 400 vertices within R)

% --- query points (Sec. 3.2) -------------------------------------------------------------------
p.gamma = 10;            % density of the query points: n_s = ceil(area * gamma / (pi R^2)), Eq. (1)
p.seed = 1;              % seed of the Poisson-disk sampling (the only random step of the method)

% --- descriptor (Sec. 3.3) ---------------------------------------------------------------------
p.nrad = 3;              % rings of the mpLBP descriptor
p.multP = 8;             % points on the first ring; ring k has (2k - 1) * multP points (multP2P)

% --- cores (Sec. 3.4) --------------------------------------------------------------------------
p.ncores = 10;           % k-means centroids of the query point descriptors, all used as cores

% --- energy (Sec. 3.5) -------------------------------------------------------------------------
p.lambda = 0.5;          % weight of the data term in the graph-cut energy
p.lambda_sc = 0.75;      % scale of the smoothness weights: w = exp(-dH^2 / (2 lambda_sc std(dH)^2))

% --- post-processing (Sec. 3.6) ----------------------------------------------------------------
p.validity = 0.10;       % a label is removed if less than this fraction of its vertices is farther
                         % than R from its border
p.area_factor = 2;       % patches smaller than pi * (area_factor * R)^2 are removed

% --- mesh ----------------------------------------------------------------------------------------
p.flip = false;          % reverse the orientation of the faces (normals pointing inwards)

% --- output --------------------------------------------------------------------------------------
p.verbose = true;        % one line per step

% --- constants -----------------------------------------------------------------------------------
p.const.shift_iterations = 10;     % iterations of the shift of the query points (it_PointsShifts)
p.const.merge_factor = 0.1;        % query points closer than merge_factor * R are merged (R/10)
p.const.hist_factor = 2;           % histograms over the vertices within hist_factor * R (2R)
p.const.max_cycles = 1000;         % expansion cycles of the graph-cut (stops earlier when the
                                   % energy no longer decreases)
end
