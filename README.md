# mpCUT

MATLAB code of mpCUT, an unsupervised method that segments a triangle mesh into regions with the same relief pattern. It combines mpLBP descriptors computed at query points with a graph-cut.

> Code of the revised paper (under review). For the review, the data and the precomputed results are in a temporary archive, whose link is available only to the reviewers. After acceptance, a permanent archive containing only the data that can be redistributed will be linked here.

## Requirements

- MATLAB R2019b or later (tested on R2024b).
- Statistics and Machine Learning Toolbox.
- Curve Fitting Toolbox, used for the plane fit of the query points.
- Parallel Computing Toolbox (optional): `parfor` runs serially without it. Only `run_runtime` needs it (memory of the workers).
- GCMex ([Bagon's wrapper](https://github.com/shaibagon/GCMex) of the GCO library of Veksler, Boykov and Kolmogorov). It is in `third_party/GCMex` as a git submodule and must be compiled once.

## Installation

GCMex is a git submodule, so clone with `--recursive` (the ZIP download of GitHub does not include it):

```
git clone --recursive https://github.com/EliaMTH/mpCUT.git
```

After a plain clone, `git submodule update --init` fetches it. `compile_gc` needs a C++ compiler set up for MEX (`mex -setup C++`). Then, in MATLAB:

```matlab
% from the folder of the repository
cd third_party/GCMex
compile_gc            % once
cd ../..
setup_mpcut           % every session: path and checks
```

## Quick start

```matlab
setup_mpcut
[v, f] = mpcut.read_mesh('model.off');
[labels, info] = mpcut.run(v, f, struct('R', 0.5));
```

`labels` gives one label per vertex. Labels are core indices, so two regions with the same label have the same pattern. `info` holds the parameters, the intermediate results (query points, descriptors, cores, labels before the post-processing) and the time of each step.

The mesh must be oriented consistently, with the normals pointing outwards: the query points move towards the valleys along the normal, so with inward normals they end up on the ridges. `mpcut.run` cleans the mesh (coincident vertices welded, repeated faces and unused vertices removed, faces of zero area left out of the geometry) but does not orient it; `params.flip = true` flips all the faces of a mesh oriented inwards.

`R` is the only parameter without a default. It is the radius of the punctual descriptor and must enclose one or two elements of the pattern; on SHREC'18 it is 0.5, about 400 vertices within R. All other parameters and their defaults are in `mpcut.default_params`. An unknown field in `params` stops the run with an error.

## Method, in steps

| Step | Function | Paper |
|---|---|---|
| mesh cleaning (no change on a clean mesh) | `mpcut.prepare_mesh` | – |
| curvature, normals, smoothness weights | `mpcut.mesh_geometry` | Sec. 3.5, Eq. (4) |
| punctual LBP of every vertex | `mpcut.punctual_lbp` | Sec. 3.3 |
| query points: Poisson-disk sampling, shift to the valleys, merge, fill | `mpcut.query_points` | Sec. 3.2, Eq. (1) |
| mpLBP histograms of the query points | `mpcut.descriptors` | Sec. 3.3 |
| cores: k-means centroids | `mpcut.find_cores` | Sec. 3.4 |
| graph-cut: alpha-expansion, labels in index order | `mpcut.graphcut_labeling` | Sec. 3.5, Eq. (5) |
| post-processing | `mpcut.postprocess` | Sec. 3.6 |

The only random step is the Poisson-disk sampling, which has its own seed (`params.seed`). The global random generator is not used. With the same seed and the same GCMex build, the results are identical.

## Reproducing the experiments

Copy `experiments/paths_template.m` to `experiments/paths_local.m` (ignored by git), rename the function, and set the data folders (see `data/README.md`). Then:

```matlab
setup_mpcut
addpath experiments experiments/shrec18 experiments/labeled_facets experiments/statuettes experiments/runtime
run_shrec18(1:3)          % SHREC'18, 30 models, 3 seeds
run_labeled_facets        % Labeled Facets, 89 surfaces, binary evaluation
run_statuettes            % the two statuettes of Fig. 9 (no ground truth)
```

The statuettes cannot be redistributed: their sources are cited in the paper. Woman praying was converted to the mesh used in the paper with MeshLab, with steps that are not documented, so a mesh prepared from the original file may give slightly different results.

Results go to `results/` (ignored by git).
- `run_shrec18` prints the mean and standard deviation over the seeds of mIoU, mIoU over the GT regions, ARI, boundary F-score (tolerance R/2) and the IoU of the small GT regions (`mpcut.eval.seg_metrics`, `mpcut.eval.boundary_f`). `results/shrec18/shrec18_metrics.csv` holds all the measures of Table 2 for every model and seed, including point accuracy, NMI and the numbers of labels.
- `run_labeled_facets` prints the means of Table 5, over the surfaces where each class covers at least 1% of the vertices.

Images of the paper (Fig. 9, Fig. 10, Fig. 11, and the results and uCM of all the SHREC'18 models), from the saved results and without recomputing them:

```matlab
addpath experiments/figures
figure_paper              % results/figures/res_<id>.png, ucm_<id>.png, nefertiti_res.png, wp_res.png
```

Time of each step and memory footprint of one run: `run_runtime('shrec18', 16, 1)` or `run_runtime('statuettes', 'nefertiti', 1)`, one run per fresh MATLAB session, because the peak memory of a process cannot be reset.

## License

GPL-3.0 (`LICENSE`). Third-party code keeps its own license: see `THIRD_PARTY.md`.

## Citation

To be added after acceptance (`CITATION.cff`).
