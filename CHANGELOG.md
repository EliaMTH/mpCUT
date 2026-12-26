# Changelog

## Revision (draft)

Differences from the code of the submitted paper (`mpCUT.m`, `mpCUTpostprocess.m` and their helpers).

### Method

- **Cores.** The cores are the k-means centroids of the query point descriptors (10 by default). In the submitted code, the centroids were grouped by spectral clustering with a threshold `thr_C`. That clustering received a distance matrix where MATLAB expects a similarity, so the groups did not follow the distances.
- **Graph-cut.** Alpha-expansion, with the labels expanded in index order and the cycles repeated while the energy decreases. The submitted code used alpha-beta swap, and GCMex visits the labels in a random order seeded by the clock, so results changed from run to run.
- **Poisson-disk sampling.** A MATLAB implementation (`poissondisk_sampling_matlab`, 'exact' mode) replaces the call to MeshLab. It has its own seed and gives n_s samples as in Eq. (1), within 2%.

### Experiments

- Statuettes (`experiments/statuettes/statuette_setup.m`): Woman praying uses the default lattice (multP 8 instead of 3), so that hair, braid and robe take one label; Nefertiti uses 15 k-means centroids as cores. R, lambda and lambda_sc are those of the submitted paper.

### Fixes

- Vertices within R of the mesh border are left out of the histograms (B15). They used to enter as LBP 0.
- Query points with no described vertex within 2R are dropped (B2).
- `AddNodesToUncoreverdAreas`: vertices with no initial sample within R no longer stop the run (B1).
- Shift of the query points (`find_query_points2`, `RemoveMultipleClusters`), on meshes with triangles much larger than the median edge. Both cases used to stop with an error:
  - a sample with no vertex within R stays where it is, as the code already did for neighbourhoods with fewer than 3 vertices;
  - when `dbscan` marks every vertex within R as noise, all of them are kept.
- Post-processing: a set of vertices with no labelled neighbour keeps its graph-cut labels (B4). Vertices left at label 0 are reassigned (A3). Both cases used to stop with an error.
- Mesh cleaning before the method (no change on a clean mesh):
  - extra columns of the vertices dropped (A10);
  - coincident vertices welded;
  - repeated faces and faces with a repeated index removed;
  - unused vertices removed (A7);
  - faces of zero area left out of the geometry (A9).

### Code

- Package `+mpcut`, with all parameters in `mpcut.default_params` and a check of unknown fields.
- Helpers in `+mpcut/private`, so that functions with the same names on the user's path do not shadow them.
- Only the functions used from toolbox_graph are included, in `+mpcut/private`; the old utilities of the submitted code are not.
- `experiments/figures/figure_paper.m` renders the images of the paper from the saved results.
- `run_labeled_facets` prints the means of Table 5.
- Poisson-disk sampling: the unused one-pass radius mode was removed; the default ('exact') is unchanged.
- License: GPL-3.0.
- Runs without the Parallel Computing Toolbox (`gcp` was called unconditionally). Checked on the factory path: no file outside the package is needed, and the output on one SHREC'18 model is identical to the final run.
