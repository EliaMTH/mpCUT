# Data

Not included in the repository. Expected structure (paths set in `experiments/paths_local.m`):

- `shrec18/models/`: the 30 models of SHREC'18 (track "recognition of geometric patterns"), OFF files `<id>_t<n>.off`, resampled as described in the paper.
- `shrec18/vLabelsGT_def.mat`: ground truth, `vLabelsGT{id}.gt`, one label per vertex.
- `labeled_facets/`: `surface_<k>.mat`, k = 1..89, with `vertex`, `face` and `facet_label` (1 = texture, per face).
- `statuettes/`: the two statuettes of Fig. 9 (`nefertiti_500ptsA_ori.ply`, `wp.ply`). They cannot be redistributed; their sources are cited in the paper.

SHREC'18 models (resampled) and ground truth: in the temporary archive of the review (link available only to the reviewers), to be replaced by a permanent archive after acceptance. Labeled Facets: from its authors (cited in the paper).
