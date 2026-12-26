function vLabels_ref = postprocess(v, f, vLabels, arcdata, C1, R, vld_thr, area_factor)
%POSTPROCESS  Post-processing of the labels (Sec. 3.6), as mpCUTpostprocess of the paper code.
%
%   lab = mpcut.postprocess(v, f, lab_gc, arcdata, C, R, validity, area_factor)
%   1. Connected patches of each label smaller than pi * (area_factor * R)^2 are removed.
%   2. Removed vertices take the most frequent label on the boundary of their connected set.
%   3. A label is removed when less than a fraction validity of its vertices is farther than R
%      from the border of its region (most of it is a thin strip, not a pattern), and its vertices
%      are reassigned as in 2.
%   4. Each label is renamed with the graph-cut label (core) that most of its vertices had.
%   Fixes active only where the paper code stops with an error (the output elsewhere does not
%   change): B4, a set of vertices to reassign with no labelled neighbour (a whole component of
%   the mesh removed) keeps the graph-cut labels; A3, vertices still at 0 before the renaming
%   take the most frequent label among their labelled neighbours, the rest keep the graph-cut
%   label.

so = struct('v_arcdata', arcdata, 'C1', C1);
arcs=so.v_arcdata(:,1:2);


full_graph=graph(table(arcs,'VariableNames',{'EndNodes'}));

vLabels_ref=vLabels;
% --------- FIND WITH INSUFFICIENT PATCHES (areas < Athr) -----------------
Athr = pi*(area_factor*R)^2; %Area threshold
for lab = unique(vLabels)'
    lab_idxs = find(vLabels == lab);
    tarcs = FindPartialArcs(arcs, lab_idxs);
    [tarcs, tarcs_decode] = rearrangeArcs(tarcs, lab_idxs);
    tarcs_decode = find(tarcs_decode ~= 0);
    tgraph = graph(table(tarcs, 'VariableNames', {'EndNodes'}));
    con_comp = conncomp(tgraph);
    n_con_comp = numel(unique(con_comp));

    if n_con_comp == 0
        vLabels_ref(lab_idxs) = 0;
    end

    for cidx=1:n_con_comp
        t_idxs=tarcs_decode(con_comp==cidx);
        [tv,tf]=cut_triangulation(v,f,t_idxs);
        if compute_tr_area(tv,tf)<(Athr)
            vLabels_ref(t_idxs)=0;
        end
    end
end
% -------------------------------------------------------------------------
% --------- DEAL WITH INSUFFICIENT PATCHES --------------------------------
% Replaced with most frequent label on boundary
getNeighbors = @(j) neighbors(full_graph, j);
node_idxs = find(vLabels_ref == 0);
if numel(node_idxs) == 1
    nb = neighbors(full_graph, node_idxs);
    targetL = FindMostFrequentLabel(vLabels_ref(nb), 0);
    vLabels_ref(node_idxs) = no_nan(targetL, vLabels(node_idxs));   % B4
else
    tarcs = FindPartialArcs(arcs, node_idxs, false);
    [tarcs, tarcs_decode] = rearrangeArcs(tarcs, node_idxs);
    tarcs_decode = find(tarcs_decode ~= 0);
    tgraph = graph(table(tarcs, 'VariableNames', {'EndNodes'}));
    con_comp = conncomp(tgraph);
    n_con_comp = numel(unique(con_comp));


    for cidx = 1:n_con_comp
        t_idxs = tarcs_decode(con_comp == cidx);
        nb = arrayfun(getNeighbors, t_idxs, 'UniformOutput', false);
        nb = setdiff(unique(vertcat(nb{:})), t_idxs);
        targetL = FindMostFrequentLabel(vLabels_ref(nb), 0);
        vLabels_ref(t_idxs) = no_nan(targetL, vLabels(t_idxs));     % B4
    end
end
% -------------------------------------------------------------------------


% --------- FIND INVALID PATCHES ------------------------------------------

labs=unique(vLabels_ref);
for j=labs'
    target_v=find(vLabels_ref==j);
    [tv,tf]=cut_triangulation(v,f,target_v);
    v_boundary_idx=vertex_close_to_border(tv,tf,R);
    if (sum(v_boundary_idx)/size(tv,1)) < vld_thr
        vLabels_ref(target_v)=0;
    end
end
% -------------------------------------------------------------------------
% --------- DEAL WITH INSUFFICIENT PATCHES --------------------------------
% Replaced with most frequent label on boundary
getNeighbors = @(j) neighbors(full_graph, j);
node_idxs = find(vLabels_ref == 0);
if numel(node_idxs) == 1
    nb = neighbors(full_graph, node_idxs);
    targetL = FindMostFrequentLabel(vLabels_ref(nb), 0);
    vLabels_ref(node_idxs) = no_nan(targetL, vLabels(node_idxs));   % B4
else
    tarcs = FindPartialArcs(arcs, node_idxs, false);
    [tarcs, tarcs_decode] = rearrangeArcs(tarcs, node_idxs);
    tarcs_decode = find(tarcs_decode ~= 0);
    tgraph = graph(table(tarcs, 'VariableNames', {'EndNodes'}));
    con_comp = conncomp(tgraph);
    n_con_comp = numel(unique(con_comp));


    for cidx = 1:n_con_comp
        t_idxs = tarcs_decode(con_comp == cidx);
        nb = arrayfun(getNeighbors, t_idxs, 'UniformOutput', false);
        nb = setdiff(unique(vertcat(nb{:})), t_idxs);
        targetL = FindMostFrequentLabel(vLabels_ref(nb), 0);
        vLabels_ref(t_idxs) = no_nan(targetL, vLabels(t_idxs));     % B4
    end
end
% -------------------------------------------------------------------------



% --------- A3: vertices still at 0 (RenameLabels would fail) -------------
z = find(vLabels_ref == 0);
while ~isempty(z)
    nz = numel(z);
    for i = 1:nz
        if z(i) > numnodes(full_graph), continue; end
        t = FindMostFrequentLabel(vLabels_ref(neighbors(full_graph, z(i))), 0);
        if ~isnan(t), vLabels_ref(z(i)) = t; end
    end
    z = find(vLabels_ref == 0);
    if numel(z) == nz
        vLabels_ref(z) = vLabels(z);
        break
    end
end
% --------- RE-ARRANGE labels & Cores -------------------------------------
vLabels_ref=RenameLabels(vLabels_ref,vLabels,so.C1);
vLabels_ref=vLabels_ref(:);
% -------------------------------------------------------------------------
end
%%
function L = no_nan(targetL, orig)
% B4: no labelled neighbour, the labels of the graph-cut stay.
if isnan(targetL)
    L = orig;
else
    L = targetL;
end
end
%%
function [targetL,missing_lab_flag]=FindMostFrequentLabel(labs,butThis)
if nargin==1
    butThis=-1;
end
labs(labs==butThis)=[];
targetL=mode(labs);

missing_lab_flag= (targetL == 0);

if missing_lab_flag
    targetL=butThis;
end

end
%%
function  tarcs=FindPartialArcs(arcs,idxs,warning_flag)
if nargin == 2
    warning_flag=true;
end

newid_translator=zeros(max(arcs(:)),1);
newid_translator(idxs)=1;
arcreg=newid_translator(arcs);
tarcs=arcs(sum(arcreg,2)==2,:);
if isempty(tarcs) && warning_flag
    warning('No arcs are found! (maybe numel(idxs) == 1 ?)');
end
end
%%
function [arc_standardized,newid_translator]=rearrangeArcs(arcs,node_idx)
newid_translator(node_idx)=1:numel(node_idx);
arc_standardized=newid_translator(arcs);

if numel(node_idx)~=max(arc_standardized(:)) % This deals with isolated points
    missing_nodes=(max(arc_standardized(:)+1):(numel(node_idx)))';
    n_mn=numel(missing_nodes);
    arc_standardized(end+1:end+n_mn,:)=repmat(missing_nodes,1,2);
end
end
%%
function [vLabels_ref_renamed, nflab_ref, C2] = RenameLabels(vLabels_ref, vLabels, C1)

% DESCRIPTION:
% This function renames the refined labels based on the majority label 
% associated with each unique reference label. It also returns the number 
% of unique reference labels and extracts Cores based on the majority label
% found.
%
% INPUTS:
%   vLabels_ref - The refined labels.
%   vLabels - The original labels.
%   C1 - The Core matrix (each column is a Core)
%
% OUTPUTS:
%   vLabels_ref_renamed - The refined label renamed based on majority
%   label
%   nflab_ref - Number of unique refined labels.
%   C2 - Extracted columns from matrix C1 based on unique reference labels.
%
%--------------------------------------------------------------------------

    % Get a list of unique reference labels
    lab_list = unique(vLabels_ref);
    
    % Initialize an array to store the new label IDs
    new_label_id = zeros(1, max(lab_list));

    % Iterate over each unique reference label
    for ll = lab_list'
        % Count unique values and their occurrences in associated labels
        [un_vL1, un_vL1_recount] = countUniqueValues(vLabels(vLabels_ref == ll));
        
        % Find the label with maximum occurrences
        new_label_id(ll) = un_vL1(find(un_vL1_recount == max(un_vL1_recount), 1));
    end

    % Rename reference labels based on the majority label
    vLabels_ref_renamed = new_label_id(vLabels_ref);
    
    % Get the number of unique reference labels
    nflab_ref = numel(lab_list);
    
    % Extract columns from matrix C1 based on unique reference labels
    C2 = C1(:, lab_list);
end
%%
function [uniqueValues, counts] = countUniqueValues(array)

% DESCRIPTION:
%   This function counts the occurrences of unique values in an array and
%   returns the unique values along with their counts.
%
% INPUTS:
%   array - Input array for which unique values are to be counted.
%
% OUTPUTS:
%   uniqueValues - Array containing unique values.
%   counts - Counts of each unique value.
%
%--------------------------------------------------------------------------


    % Find unique values and their counts
    [uniqueValues, ~, idx] = unique(array);
    counts = histcounts(idx, 1:numel(uniqueValues) + 1);
end







