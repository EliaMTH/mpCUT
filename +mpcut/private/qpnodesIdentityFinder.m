function qpnodes_id=qpnodesIdentityFinder(qpnodes,qp,R)

pp_idx=rangesearch(qp,qpnodes,R);
qpnodes_id=zeros(numel(pp_idx),1);
for j=1:numel(pp_idx)
    if numel(pp_idx{j})>0
        qpnodes_id(j)=pp_idx{j}(1);
    end
end

end