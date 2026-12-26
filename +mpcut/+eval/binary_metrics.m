function m = binary_metrics(lab, gt)
%BINARY_METRICS  Metrics against a binary ground truth (texture / non-texture), per vertex.
%
%   m = mpcut.eval.binary_metrics(lab, gt)
%   Each label goes to the GT class it overlaps most (ties: texture, the positive class). Then
%   accuracy, precision, recall, F1 and IoU of the texture class, IoU of the non-texture class,
%   mIoU of the two (NaN where a class is absent). m.pred: the binary prediction per vertex.
gt = gt(:) > 0;
[ul, ~, li] = unique(lab(:));
ntex = accumarray(li, double(gt), [numel(ul) 1]);
ntot = accumarray(li, 1, [numel(ul) 1]);
map_tex = ntex >= ntot - ntex;
pred = map_tex(li);
tp = nnz(pred & gt); fp = nnz(pred & ~gt); fn = nnz(~pred & gt); tn = nnz(~pred & ~gt);
m.acc = (tp + tn) / numel(gt);
m.prec = tp / (tp + fp);
m.rec = tp / (tp + fn);
m.f1 = 2 * tp / (2 * tp + fp + fn);
m.iou_t = tp / (tp + fp + fn);
m.iou_n = tn / (tn + fp + fn);
if tp + fn == 0, m.rec = NaN; m.f1 = NaN; m.iou_t = NaN; end
if tn + fp == 0, m.iou_n = NaN; end
m.miou = mean([m.iou_t, m.iou_n], 'omitnan');
m.nlab_tex = nnz(map_tex);
m.pred = pred;
end
