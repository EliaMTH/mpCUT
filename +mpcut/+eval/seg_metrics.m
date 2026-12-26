function m = seg_metrics(gt, lab)
%SEG_METRICS  Segmentation metrics against a multi-label ground truth (per vertex).
%
%   m = mpcut.eval.seg_metrics(gt, lab)
%   From the contingency table N (GT regions x labels, number of vertices):
%   - miou: IoU summed over the GT region / label pairs of the Hungarian matching (matchpairs),
%     divided by max(number of GT regions, number of labels): unmatched regions or labels count 0;
%   - miou_gt: the same sum divided by the number of GT regions (extra labels not penalized);
%   - acc: fraction of the vertices in matched pairs;
%   - ari (adjusted Rand index), nmi (normalized mutual information), vi (variation of
%     information, natural log);
%   - n_gt, n_lab, dlab = n_lab - n_gt;
%   - region_iou: IoU of each GT region with its matched label (0 if unmatched), and region_frac:
%     its share of the vertices. The paper's 'small regions' score is the mean of region_iou over
%     the regions with region_frac < 0.25, pooled over all the models.
[ug, ~, gi] = unique(gt(:));
[ul, ~, li] = unique(lab(:));
N = accumarray([gi li], 1, [numel(ug) numel(ul)]);
n = sum(N(:));
a = sum(N, 2);
b = sum(N, 1);
IoU = N ./ (a + b - N);
pairs = matchpairs(-IoU, 0);
idx = sub2ind(size(IoU), pairs(:, 1), pairs(:, 2));
m.n_gt = numel(ug);
m.n_lab = numel(ul);
m.dlab = m.n_lab - m.n_gt;
m.miou = sum(IoU(idx)) / max(m.n_gt, m.n_lab);
m.miou_gt = sum(IoU(idx)) / m.n_gt;
m.acc = sum(N(idx)) / n;
m.region_iou = zeros(numel(ug), 1);
m.region_iou(pairs(:, 1)) = IoU(idx);
m.region_frac = a / n;
c2 = @(x) x.*(x - 1)/2;
sij = sum(c2(N(:)));
sa = sum(c2(a));
sb = sum(c2(b));
e = sa*sb/c2(n);
mx = (sa + sb)/2;
if mx == e, m.ari = NaN; else, m.ari = (sij - e)/(mx - e); end
pij = N / n;
pab = (a / n) * (b / n);
nz = pij > 0;
I = sum(pij(nz) .* log(pij(nz) ./ pab(nz)));
pa = a(a > 0) / n;
pb = b(b > 0) / n;
Ha = -sum(pa .* log(pa));
Hb = -sum(pb .* log(pb));
if Ha + Hb == 0, m.nmi = NaN; else, m.nmi = 2*I/(Ha + Hb); end
m.vi = Ha + Hb - 2*I;
end
