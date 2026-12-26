# Third-party code

| Code | Where | Origin | License |
|---|---|---|---|
| GCMex (graph-cut) | `third_party/GCMex` (git submodule, not modified) | S. Bagon's MATLAB wrapper of the GCO library of O. Veksler, Y. Boykov, V. Kolmogorov | wrapper: GPLv2 (`LICENSE.TXT`); GCO: research use only (`GC_README.txt`) |
| toolbox_graph (curvature, mesh reading) | the functions used are copied in `+mpcut/private`; license in `third_party/toolbox_graph/LICENSE` | G. Peyré, `gpeyre/matlab-toolboxes`; `compute_curvature.m` modified | BSD (`LICENSE`); copyright in the headers |
| Poisson-disk sampling | `+mpcut/private/poissondisk_sampling_matlab.m` | written for mpCUT | GPL-3.0, as the repository |
| plot_mesh (toolbox_graph), for the images | `experiments/figures/private/`, with `getoptions` and `check_face_vertex` | G. Peyré, `gpeyre/matlab-toolboxes`; `plot_mesh.m` modified (`cameramenu` replaced by `cameratoolbar`) | BSD (`third_party/toolbox_graph/LICENSE`) |

Functions copied in `+mpcut/private` from toolbox_graph: `check_face_vertex`, `clamp`, `compute_curvature`, `compute_mesh_weight`, `compute_normal`, `compute_vertex_face_ring`, `convert_gim2mesh`, `getoptions`, `load_gim`, `perform_mesh_smoothing`, `progressbar`, `read_gim`, `read_mesh`, `read_mfile`, `read_obj`, `read_off`, `read_ply`, `read_smf`, `read_tet`, `read_wrl`, `tet2tri`, `triangulation2adjacency`. They are private so that functions with the same names elsewhere on the user's path do not shadow them.
