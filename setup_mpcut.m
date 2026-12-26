function setup_mpcut()
%SETUP_MPCUT  Adds mpCUT and GCMex to the path and checks the requirements.
%
%   Run once per MATLAB session, from any folder. Requirements: MATLAB R2019b or later,
%   Statistics and Machine Learning Toolbox, Curve Fitting Toolbox (plane fit of the query
%   points); Parallel Computing Toolbox optional (parfor runs serially without it). GCMex
%   (third_party/GCMex, git submodule) must be compiled once with compile_gc.

root = fileparts(mfilename('fullpath'));
addpath(root);
gc = fullfile(root, 'third_party', 'GCMex');
addpath(gc);
assert(~verLessThan('matlab', '9.7'), 'mpCUT needs MATLAB R2019b or later');
v = ver;
names = {v.Name};
need = {'Statistics and Machine Learning Toolbox', 'Curve Fitting Toolbox'};
for i = 1:numel(need)
    if ~any(strcmp(names, need{i}))
        warning('mpcut:setup', 'mpCUT needs the %s', need{i});
    end
end
if exist('GraphCutMex', 'file') ~= 3
    warning('mpcut:setup', 'GCMex is not compiled: run compile_gc in %s (see third_party/GCMex/README.md)', gc);
end
w = which('GraphCut');
if ~isempty(w) && ~startsWith(w, gc)                % no GraphCut at all: the warning above
    warning('mpcut:setup', 'another GraphCut shadows the one of mpCUT: %s', w);
end
end
