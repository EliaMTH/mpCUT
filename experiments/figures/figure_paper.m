function figure_paper(what, ids)
%FIGURE_PAPER  Images of the paper rendered from the saved results (Fig. 9, Fig. 10, Fig. 11, and
%   the results and uCM of all the SHREC'18 models).
%
%   figure_paper(what, ids)
%     what  'shrec'   one image per SHREC'18 model, result of seed 1 (Fig. 10):
%                     results/figures/res_<id>.png
%           'ucm'     one uCM image per model (Fig. 11): ground truth and result, camera of the
%                     paper, and the matrix of the IoUs with 2 decimals, the best match of each row
%                     marked: results/figures/ucm_<id>.png
%           'statues' the two statuettes of Fig. 9 (front view): results/figures/nefertiti_res.png,
%                     wp_res.png
%           default: all three
%     ids   SHREC'18 IDs (prefix of the file name), default 1:30
%
%   Labels: results/shrec18/seed1 (run_shrec18) and results/statuettes (run_statuettes); nothing is
%   recomputed. Base MATLAB only (R2020a or later).
%   GT: vLabelsGT{id}. Camera of the SHREC'18 models: stageData_front.mat (the camera of the
%   submitted figures), indexed by the file order wM. Each label takes the colour of the GT region
%   it is matched to (Hungarian on IoU, as the mIoU); unmatched labels take the next colours of the
%   same palette, so that the result images and the uCM images use the same colours.
%   Statuettes (no GT): colours by decreasing label size.
%   Rendering: plot_mesh of toolbox_graph (G. Peyre, BSD license, see THIRD_PARTY.md) and two
%   helpers of the submitted code, in private/.

if nargin < 1 || isempty(what), what = {'shrec', 'ucm', 'statues'}; end
if nargin < 2 || isempty(ids), ids = 1:30; end
what = cellstr(what);
here = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(here));
addpath(repo);
setup_mpcut;
addpath(fullfile(repo, 'experiments'));                            % get_paths
P = get_paths();
outdir = fullfile(P.results, 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end

if any(ismember(what, {'shrec', 'ucm'}))
    front = load_stage(fullfile(here, 'stageData_front.mat'));
    G = load(P.shrec18_gt, 'vLabelsGT');
    L = dir(fullfile(P.shrec18_models, '*.off'));
    names = sort({L.name});                                       % file order wM, as run_shrec18
    for id = ids(:)'
        wM = find(cellfun(@(s) sscanf(s, '%d') == id, names));
        name = names{wM};
        [v, f] = mpcut.read_mesh(fullfile(P.shrec18_models, name));
        S = load(fullfile(P.results, 'shrec18', 'seed1', strrep(name, '.off', '.mat')), 'labels', 'm');
        gt = G.vLabelsGT{id}.gt(:);
        lab = double(S.labels(:));
        assert(numel(gt) == size(v, 1) && numel(lab) == size(v, 1), 'model %d: sizes', id);
        C = match(gt, lab);
        imgL = render_stage(v, f, C.lab_col(C.li, :), front(wM));
        if ismember('shrec', what)
            imwrite(imgL, fullfile(outdir, sprintf('res_%02d.png', id)));
        end
        if ismember('ucm', what)
            imgG = render_stage(v, f, C.gt_col(C.gi, :), front(wM));
            ucm_image(imgG, imgL, C, id, fullfile(outdir, sprintf('ucm_%02d.png', id)));
        end
        fprintf('model %2d (%s, wM %2d): %d GT regions, %d labels, mIoU %.3f\n', id, name, wM, ...
            size(C.U, 1), size(C.U, 2), S.m.miou);
    end
end

if ismember('statues', what)
    addpath(fullfile(repo, 'experiments', 'statuettes'));
    ST = statuette_setup();
    out = struct('nefertiti', 'nefertiti_res.png', 'woman_praying', 'wp_res.png');
    for i = 1:numel(ST)
        [v, f] = mpcut.read_mesh(fullfile(P.statuettes, ST(i).file));
        S = load(fullfile(P.results, 'statuettes', [ST(i).name '.mat']), 'labels', 'info');
        p = ST(i).params;
        same = all(cellfun(@(fn) isfield(S.info.params, fn) && isequal(S.info.params.(fn), p.(fn)), fieldnames(p)));
        assert(same, '%s: the saved result has another setup than statuette_setup; run run_statuettes', ST(i).name);
        lab = double(S.labels(:));
        fprintf('%s: %d labels\n', ST(i).name, numel(unique(lab)));
        [ul, ~, li] = unique(lab);
        [~, o] = sort(accumarray(li, 1), 'descend');
        col = zeros(numel(ul), 3);
        pal = palette();
        col(o, :) = pal(1:numel(ul), :);
        c = mean([min(v); max(v)]);
        d = 3 * max(max(v) - min(v));
        img = render_cam(v, f, col(li, :), c, c + [0 0 d]);
        imwrite(img, fullfile(outdir, out.(ST(i).name)));
    end
end
end

% -------------------------------------------------------------------------------------------------

function C = match(gt, lab)
% IoU matrix U (GT regions x labels), with the labels ordered as: labels matched to the GT regions
% (Hungarian on IoU) in the order of the regions, then the unmatched ones by decreasing size.
% Colours: GT region i takes palette row i; a matched label the colour of its region; unmatched
% labels the next rows of the palette.
[ug, ~, gi] = unique(gt(:));
[ul, ~, li0] = unique(lab(:));
m = numel(ug); n = numel(ul);
N = accumarray([gi li0], 1, [m n]);
U = N ./ (sum(N, 2) + sum(N, 1) - N);
pairs = matchpairs(-U, 0);
[~, o] = sort(pairs(:, 1));
pairs = pairs(o, :);
um = setdiff(1:n, pairs(:, 2));
[~, so] = sort(sum(N(:, um), 1), 'descend');
ord = [pairs(:, 2)' um(so)];                       % new column j = old label ord(j)
newpos = zeros(1, n);
newpos(ord) = 1:n;
pal = palette();
assert(m + numel(um) <= size(pal, 1), 'not enough colours');
C.U = U(:, ord);
C.gi = gi;
C.li = reshape(newpos(li0), [], 1);
C.gt_col = pal(1:m, :);
C.lab_col = zeros(n, 3);
C.lab_col(1:size(pairs, 1), :) = C.gt_col(pairs(:, 1), :);
C.lab_col(size(pairs, 1) + 1:end, :) = pal(m + (1:numel(um)), :);
C.matched_row = [pairs(:, 1)' zeros(1, numel(um))];
end

function p = palette()
% MATLAB 'lines' colours, then neutral and extra hues for the labels beyond seven.
p = [lines(7); 0.45 0.45 0.45; 0.78 0.78 0.78; 0.95 0.55 0.75; 0.55 0.35 0.20; 0.15 0.15 0.15];
end

function img = render_stage(v, f, col, stage)
% One view with the camera and light of the submitted figures (stageData), cropped.
fg = figure('Visible', 'off', 'Position', [0 0 800 600], 'Color', 'w');
axes(fg, 'Position', [0 0 1 1]);
plot_mesh_color(v, f, col);
SetStage(stage);
img = crop(print(fg, '-RGBImage', '-r200'));
close(fg);
end

function img = render_cam(v, f, col, target, pos)
% One view from pos towards target, up = +y, headlight (as check_release_statues), cropped.
fg = figure('Visible', 'off', 'Position', [0 0 600 800], 'Color', 'w');
axes(fg, 'Position', [0 0 1 1]);
plot_mesh_color(v, f, col);
delete(findobj(gca, 'Type', 'Light'));
set(gca, 'CameraTarget', target, 'CameraPosition', pos, 'CameraUpVector', [0 1 0]);
camva(gca, 'auto');
camlight(gca, 'headlight');
img = crop(print(fg, '-RGBImage', '-r200'));
close(fg);
end

function img = crop(img)
mask = any(img < 245, 3);
r = find(any(mask, 2));
c = find(any(mask, 1));
if ~isempty(r)
    img = img(max(1, r(1) - 6):min(end, r(end) + 6), max(1, c(1) - 6):min(end, c(end) + 6), :);
end
end

function ucm_image(imgG, imgL, C, id, png)
% Ground truth and result side by side, the uCM below: entry (i, j) = IoU of GT region i and
% label j, 2 decimals; the largest entry of each row in bold with an orange frame. Coloured
% squares next to the rows and columns give the colour of each region and label in the renders.
[m, n] = size(C.U);
W = 10; H = 9.5; fs = 9;                                   % cm, pt
fig = figure('Visible', 'off', 'Units', 'centimeters', 'Position', [1 1 W H], 'Color', 'w');
annotation(fig, 'textbox', [0 0.935 1 0.06], 'String', sprintf('SHREC''18 model %d', id), 'EdgeColor', 'none', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', fs + 1, 'FontWeight', 'bold');
top = 0.43;                                                % renders above this height (normalized)
axG = axes(fig, 'Position', [0.01 top 0.48 0.47]);
imshow(imgG, 'Parent', axG);
title(axG, 'Ground truth', 'FontSize', fs, 'FontWeight', 'normal');
axL = axes(fig, 'Position', [0.51 top 0.48 0.47]);
imshow(imgL, 'Parent', axL);
title(axL, 'mpCUT', 'FontSize', fs, 'FontWeight', 'normal');

% matrix: square cells, centred in the free area below the renders
x0 = 1.7; x1 = W - 0.3; y0 = 0.25; y1 = top * H - 1.0;    % cm; room on the left and on top for the keys
c = min([(x1 - x0) / n, (y1 - y0) / m, 1.25]);
ax = axes(fig, 'Units', 'centimeters', 'Position', [x0 + ((x1 - x0) - n * c) / 2, y0 + ((y1 - y0) - m * c) / 2, n * c, m * c]);
imagesc(ax, C.U, [0 1]);
cmap = [linspace(1, 0.03, 256)' linspace(1, 0.19, 256)' linspace(1, 0.42, 256)'];
colormap(ax, cmap);
set(ax, 'XTick', [], 'YTick', [], 'Box', 'on', 'XLim', [0.5 n + 0.5], 'YLim', [0.5 m + 0.5], 'YDir', 'reverse');
hold(ax, 'on');
[~, jbest] = max(C.U, [], 2);
for i = 1:m
    for j = 1:n
        best = j == jbest(i);
        tc = [0 0 0]; if C.U(i, j) > 0.5, tc = [1 1 1]; end
        text(ax, j, i, sprintf('%.2f', C.U(i, j)), 'HorizontalAlignment', 'center', 'FontSize', fs, ...
            'Color', tc, 'FontWeight', ternary(best, 'bold', 'normal'));
    end
    rectangle(ax, 'Position', [jbest(i) - 0.5 + 0.04, i - 0.5 + 0.04, 0.92, 0.92], 'EdgeColor', [0.93 0.45 0.05], ...
        'LineWidth', 2);
end
s = 0.32;                                                  % size of the coloured squares, in cells
for i = 1:m
    rectangle(ax, 'Position', [0.5 - 0.08 - s, i - s / 2, s, s], 'FaceColor', C.gt_col(i, :), 'EdgeColor', 'k', ...
        'LineWidth', 0.5, 'Clipping', 'off');
    text(ax, 0.5 - 0.14 - s, i, sprintf('GT %d', i), 'HorizontalAlignment', 'right', 'FontSize', fs, 'Clipping', 'off');
end
for j = 1:n
    rectangle(ax, 'Position', [j - s / 2, 0.5 - 0.08 - s, s, s], 'FaceColor', C.lab_col(j, :), 'EdgeColor', 'k', ...
        'LineWidth', 0.5, 'Clipping', 'off');
    text(ax, j, 0.5 - 0.14 - s, sprintf('L%d', j), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', fs, 'Clipping', 'off');
end
% print -RGBImage + imwrite, as for the renders (on MATLAB Online exportgraphics left some files
% empty), and a check of the written file
img = crop(print(fig, '-RGBImage', '-r300'));
close(fig);
imwrite(img, png);
d = dir(png);
assert(~isempty(d) && d.bytes > 0, 'uCM image not written: %s', png);
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

function s = load_stage(file)
S = load(file);
fn = fieldnames(S);
s = S.(fn{1});
end
