function P = paths_template()
%PATHS_TEMPLATE  Where the data are. Copy this file to paths_local.m (ignored by git), rename the
%   function to paths_local and set the folders of your machine. See data/README.md.
P.shrec18_models = fullfile('..', 'data', 'shrec18', 'models');     % the 30 OFF files
P.shrec18_gt = fullfile('..', 'data', 'shrec18', 'vLabelsGT_def.mat');
P.labeled_facets = fullfile('..', 'data', 'labeled_facets');          % surface_<k>.mat, k = 1..89
P.statuettes = fullfile('..', 'data', 'statuettes');                  % meshes and setup files
P.results = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'results');
end
