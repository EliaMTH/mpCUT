function [new_v,new_f,nv_idx]=cut_triangulation(v,f,nv_idx,verbose_flag)

if nargin==3
    verbose_flag=0;
end

nv=size(v,1);
nnv=numel(nv_idx);
nv_idx=sort(nv_idx);
new_v=v(nv_idx,:);

cc=1;
new_identity=zeros(1,nv)-1;
for j=1:nv
    if nv_idx(cc)==j
        new_identity(j)=cc;
        cc=cc+1;
        if cc>nnv
            break;
        end
    end
end

new_f=new_identity(f);
[r,~]=find(new_f==-1);
new_f(r,:)=[];

%% Duplicated vertices check
% Will leave unused vertices.
[uniq_new_v,uniq_location,uniq_location_rec]=unique(new_v,'rows','stable');
if size(uniq_new_v,1)~=size(new_v,1)
    if verbose_flag==1
        fprintf('Duplicated vertices detected. Solving... ')
    end
    dupl_pts_idx=setdiff(1:size(new_v,1),uniq_location);
    for j=1:numel(dupl_pts_idx)
        new_f(new_f==dupl_pts_idx(j))=uniq_location_rec(dupl_pts_idx(j));
    end  
    
    if verbose_flag==1
        disp('Done.');
    end
end


%% Bad faces removal
badf_chk=(new_f(:,1)-new_f(:,2))==0 |...
            (new_f(:,2)-new_f(:,3))==0 |...
            (new_f(:,1)-new_f(:,3))==0;
if sum(badf_chk)>0
    if verbose_flag==1
        fprintf('Bad Faces detected. Solving... ')
    end
    new_f(badf_chk,:)=[];
    if verbose_flag==1
        disp('Done.');
    end
end


%% Unused vertices check
actually_used_vertices=unique(new_f(:));
unused_v=setdiff(1:size(new_v,1),actually_used_vertices);

if numel(unused_v)>0
    if verbose_flag==1
        fprintf('Unused vertices detected. Solving... ')
    end
    new_f_labels=1:numel(actually_used_vertices);
    newf_reg(1,:)=1:size(new_v,1);
    newf_reg(unused_v)=-1;
    newf_reg(newf_reg~=-1)=new_f_labels;
    
    new_v(unused_v,:)=[];
    nv_idx(unused_v)=[];
    
    new_f=newf_reg(new_f);
    
    if verbose_flag==1
        disp('Done.');
    end

end

end