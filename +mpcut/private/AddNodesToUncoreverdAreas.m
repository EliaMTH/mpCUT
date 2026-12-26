function qp=AddNodesToUncoreverdAreas(qp,v,R,qp_initial_sample)
%ADDNODESTOUNCOREVERDAREAS  AddNodesToUncoreverdAreas of the submitted code, with one fix.
%
%   Same as the original when every uncovered vertex has an initial sample within R (then the
%   output is identical). The original stops with an index error when an uncovered vertex has
%   no initial sample within R (seen with gamma 2.5): here such a vertex is added itself as a
%   query point, as the paper describes, unless a vertex added before is within R of it.

AddNodesFlag=false;

pp_idx=rangesearch(qp,v,R);
for j=1:numel(pp_idx)
    if numel(pp_idx{j})==0
        AddNodesFlag=true;
        break;
    end
end


if AddNodesFlag
    samples_idx=rangesearch(qp_initial_sample,v,R);

    sample_available_reg=false(1,size(qp_initial_sample,1));
    sample_namelist=1:numel(sample_available_reg);
    nosample=false(numel(samples_idx),1);

    for j=1:numel(samples_idx)
        if numel(pp_idx{j})==0
            if isempty(samples_idx{j})
                nosample(j)=true;          % fix: handled below
            elseif numel(intersect(sample_namelist(sample_available_reg),samples_idx{j}))==0
                sample_available_reg(samples_idx{j}(1))=true;
            end
        end
    end
    qp=[qp;qp_initial_sample(sample_available_reg,:)];

    % fix: uncovered vertices without an initial sample within R, the vertex itself
    jj=find(nosample);
    added=zeros(0,3);
    for j=jj(:)'
        if isempty(added) || min(sum((added-v(j,:)).^2,2))>R^2
            added(end+1,:)=v(j,:); %#ok<AGROW>
        end
    end
    qp=[qp;added];
end
