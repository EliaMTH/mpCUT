function cleaned_v=clean_messy_points(v,dd)

pp_idx=rangesearch(v,v,dd);
use_this_idx=ones(1,size(v,1));
for j=1:numel(pp_idx)
    if numel(pp_idx{j})>1 && use_this_idx(j)==1
        v(j,:)=sum(v(pp_idx{j},:))/numel(pp_idx{j});
        use_this_idx(pp_idx{j}(2:end))=0;
    end
end

cleaned_v=v(use_this_idx==1,:);

end