function T = run_runtime(dataset, item, seed)
%RUN_RUNTIME  Time of each step and memory footprint of one run of mpCUT (Sec. 5.4).
%
%   T = run_runtime('shrec18', wM, seed)        SHREC'18 model wM (file order), R 0.5
%   T = run_runtime('statuettes', name, seed)   'nefertiti' or 'woman_praying', parameters of
%                                               statuette_setup
%   Meant for a fresh MATLAB session (one run per session), because the peak memory of a process
%   cannot be reset:
%     matlab -batch "addpath experiments/runtime; run_runtime('shrec18', 16, 1)"
%   Starts the parallel pool (default profile), then records the working set of the client and of
%   each worker, runs mpcut.run, and records the peak working set of each process. Footprint =
%   sum over the processes of (peak - working set before the run): the peaks of different
%   processes need not be simultaneous, so it is an upper bound of the extra memory in use at
%   any time. Also the peak of the client alone. Windows (.NET Process) and Linux (/proc);
%   elsewhere the memory columns are NaN.
%   Appends a row to results/runtime/runtime.csv.

if nargin < 3 || isempty(seed), seed = 1; end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here), fullfile(fileparts(here), 'statuettes'));
P = get_paths();
switch dataset
    case 'shrec18'
        L = dir(fullfile(P.shrec18_models, '*.off'));
        names = sort({L.name});
        file = fullfile(P.shrec18_models, names{item});
        name = erase(names{item}, '.off');
        params = struct('R', 0.5);
    case 'statuettes'
        S = statuette_setup();
        S = S(strcmp({S.name}, item));
        assert(numel(S) == 1, 'unknown statuette %s', item);
        file = fullfile(P.statuettes, S.file);
        name = S.name;
        params = S.params;
    otherwise
        error('unknown dataset %s', dataset);
end
params.seed = seed;
params.verbose = false;
[v, f] = mpcut.read_mesh(file);
pool = gcp();
mem = @() [ws_now(), ws_peak()];
c0 = mem();
w0 = cell2mat(fetchOutputs(parfevalOnAll(pool, mem, 1), 'UniformOutput', false));
[labels, info] = mpcut.run(v, f, params);
c1 = mem();
w1 = cell2mat(fetchOutputs(parfevalOnAll(pool, mem, 1), 'UniformOutput', false));
gb = 2^30;
foot = (max(c1(2) - c0(1), 0) + sum(max(w1(:, 2) - w0(:, 1), 0))) / gb;
t = info.time;
T = table(string(dataset), string(name), seed, size(v, 1), size(f, 1), size(info.qp.qp, 1), numel(unique(labels)), ...
    pool.NumWorkers, t.mesh, t.geometry, t.lbp, t.query_points, t.descriptors, t.cores, t.graphcut, t.postprocess, ...
    t.total, c0(1) / gb, c1(2) / gb, (c1(2) - c0(1)) / gb, sum(w0(:, 1)) / gb, sum(w1(:, 2)) / gb, foot, ...
    string(computer), string(version('-release')), ...
    'VariableNames', {'dataset', 'model', 'seed', 'nv', 'nf', 'nq', 'n_lab', 'workers', 't_mesh', 't_geometry', ...
    't_lbp', 't_query_points', 't_descriptors', 't_cores', 't_graphcut', 't_postprocess', 't_total', ...
    'client_before_GB', 'client_peak_GB', 'client_extra_GB', 'workers_before_GB', 'workers_peak_GB', ...
    'footprint_GB', 'platform', 'matlab'});
od = fullfile(P.results, 'runtime');
if ~exist(od, 'dir'), mkdir(od); end
fc = fullfile(od, 'runtime.csv');
if isfile(fc)
    T0 = readtable(fc, 'TextType', 'string');
    writetable([T0; T], fc);
else
    writetable(T, fc);
end
fprintf(['%s %s seed %d: %d vertices, %d query points, %d labels, %d workers | total %.0f s (LBP %.0f, ' ...
    'query points %.0f, graph-cut %.0f) | client %.2f GB extra (peak %.2f GB), footprint %.2f GB\n'], dataset, name, ...
    seed, size(v, 1), size(info.qp.qp, 1), numel(unique(labels)), pool.NumWorkers, t.total, t.lbp, t.query_points, ...
    t.graphcut, (c1(2) - c0(1)) / gb, c1(2) / gb, foot);
end

function b = ws_now()
% Working set of this process, bytes.
if ispc
    p = System.Diagnostics.Process.GetCurrentProcess();
    p.Refresh();
    b = double(p.WorkingSet64);
elseif isunix && isfile('/proc/self/status')
    b = proc_status('VmRSS');
else
    b = NaN;
end
end

function b = ws_peak()
% Peak working set of this process since it started, bytes.
if ispc
    p = System.Diagnostics.Process.GetCurrentProcess();
    p.Refresh();
    b = double(p.PeakWorkingSet64);
elseif isunix && isfile('/proc/self/status')
    b = proc_status('VmHWM');
else
    b = NaN;
end
end

function b = proc_status(key)
s = fileread('/proc/self/status');
tok = regexp(s, [key ':\s*(\d+)\s*kB'], 'tokens', 'once');
b = str2double(tok{1}) * 1024;
end
