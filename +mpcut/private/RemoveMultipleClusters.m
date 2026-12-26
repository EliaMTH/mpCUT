function [pp_idx,pp_dist]=RemoveMultipleClusters(v,c_center,pp_idx,pp_dist,R)
% RemoveMultipleClusters of mpCUT_DEFINITIVE/mpCUT_tools, with two guards that trigger only where the
% original always ended in an error in find_query_points2 (empty pp_idx{j}); found on Labeled Facets,
% surfaces with triangles much larger than the median edge:
%   - no vertex within R: the empty neighbourhood is left as it is (dbscan errors on empty input);
%   - every vertex within R is dbscan noise (no two within R/4): all of them are kept.
% Known issue A4, kept for reproducibility: cl==cl(k) where cl==cl_id(k) is meant.
for j=1:numel(pp_idx)
    if isempty(pp_idx{j}), continue; end   % guard: no vertex within R
    tpoints=v(pp_idx{j},:);
    cl=dbscan(tpoints,R/4,2);
    cl_id=unique(cl);
    cl_id(cl_id==-1)=[];
    cl_n=numel(cl_id);
    if cl_n==0, continue; end   % guard: every point is dbscan noise, keep them all
    cl_dist=zeros(1,cl_n);
    
%     if cl_n>1
%         1;
%     end
    
    
    for k=1:cl_n
        cl_dist(k)=norm(mean(tpoints(cl==cl(k),:))-c_center(j,:));
    end
    pp_idx{j}=pp_idx{j}(cl==find(cl_dist==min(cl_dist),1));
    if iscell(pp_dist)~=0
        pp_dist{j}=pp_dist{j}(cl==find(cl_dist==min(cl_dist),1));
    end
end
