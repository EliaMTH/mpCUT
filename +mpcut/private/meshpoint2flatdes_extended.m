function output=meshpoint2flatdes_extended(v,R,pp_idx,point_distance,nrad,P,main_dir,point_descriptor,help_direction,normals)

% deal with hf, angles, scalar punctual descriptor.

if size(v,1)==3
    v=v';
end

if numel(P)==1 && nrad>1
    P=ones(1,nrad)*P;
end

empty_flags=0;
fixed_flags=0;
issued_flags=0;
% [idx,point_distance]=rangesearch(v,v(vc,:),R); %vc is here too
% point_distance=point_distance{1};
% pp_idx=idx{1};
npp=numel(pp_idx);

% % %[rp,~,rot_main_dir]=regrplane(v(pp_idx,:),main_dir);
help_rot=[null(help_direction),help_direction'];
[rp,Rrot,rot_main_dir]=regrplane((v(pp_idx,:)-repmat(v(pp_idx(1),:),npp,1))*help_rot,main_dir);



% [rp,Rrot,rot_main_dir]=regrplane(v(pp_idx,:)-repmat(v(pp_idx(1),:),npp,1),main_dir);
% rp=rotated points
% 2nd output=plane directional vector
% rp=rp-repmat(rp(1,:),npp,1);
if (help_direction*help_rot*Rrot)*([0,0,1]')<=0   % No help_rot here, since it
    % should be applied to both
    % vects
    rp=rp*[1 0 0; 0 1 0; 0 0 -1];
end

% rp=rotated points
% 2nd output=plane directional vector

p2d=rp(:,1:2);%<-- points on plane, considered in 2D.
cp2d=p2d-repmat(p2d(1,1:2),npp,1); %centered in the seed
vdir1=rot_main_dir(1:2)/norm(rot_main_dir(1:2));
vdir2=null(vdir1)';
crp2d=cp2d*[vdir1',vdir2'];


% Split in areas & highfield
drh=R/nrad;
dth=2*pi./P;
[th,~]=cart2pol(crp2d(:,1),crp2d(:,2));
th=th+pi; % fixing tetha interval ([-pi pi]->[0 2pi])
scalar_descr=zeros(npp,1);
point_labels=cell(1,nrad);
for j=1:nrad
    point_labels{j}=cell(1,P(j));
end



if strcmp(point_descriptor,'angle')==0
    
    if numel(P)==1 || numel(P)==nrad
        if numel(P)==1
            P=P*ones(1,nrad);
        end
        
        for j=2:npp
            tlev=ceil(point_distance(j)/drh);   % I use point distance,
            % remember Silvia's talk about
            % projection.
            tsec=ceil(th(j)/dth(tlev));
            point_labels{tlev}{tsec}=[point_labels{tlev}{tsec},j];
        end
    else
        error('P can be a scalar or an array of size nrad.')
    end
    
    if isnumeric(point_descriptor)==1
        for j=1:npp
            scalar_descr(j)=point_descriptor(pp_idx(j));
        end
    elseif strcmp(point_descriptor,'hf')==1
        for j=1:npp
            scalar_descr(j)=rp(j,3)-rp(1,3);
        end
    end
    
    %NOTE: first entry is the seed, thus there is an additional level (level 0)
    %with only the seed.
    
    %FROM NOW ON, point sorting is that of the flat patch.
    
    for jR=1:nrad
        for jP=1:P(jR)
            if numel(point_labels{jR}{jP})==0
                issued_flags=issued_flags+1;
            end
        end
    end
    
    % Build Descriptor
    des=cell(1,nrad);
    for jR=1:nrad
        tmp_des_level=zeros(1,P(jR));
        for jP=1:P(jR)
            vlist=point_labels{jR}{jP};
            [xc,yc]=pol2cart(dth(jR)*(jP-.5),drh*(jR-.5));
            ws=gauss_filter(crp2d(vlist,:),[xc,yc],...
                .5*drh,.3*drh*(jR-.5)*sin(dth(jR)/2),pi-dth(jR)*(jP-.5));
			tdescr_values=scalar_descr(vlist);
            if numel(vlist)==0
                tmp_des_level(jP)=0;
                empty_flags=empty_flags+1;
            else
                if sum(ws)==0
                    tmp_des_level(jP)=0;
                else
                    tmp_des_level(jP)=tdescr_values'*ws/sum(ws);
                end
            end
        end
        des{jR}=tmp_des_level;
    end
else
    %ANGLE case
    cc=0;
    for jR=1:nrad
        for jP=1:P(jR)
            cc=cc+1;
            [xc(cc,1),yc(cc,1)]=pol2cart(dth(jR)*(jP-.5),drh*(jR-.5));
        end
    end
    
    closer_pt=rangesearch(crp2d,[xc,yc],drh);
    
    des=cell(1,nrad);
    cc=0;
    for jR=1:nrad
        tmp_des_level=zeros(1,P(jR));
        for jP=1:P(jR)
            cc=cc+1;
            if numel(closer_pt{cc})==0
                empty_flags=empty_flags+1;
            else
                sector_normal=normals(pp_idx(closer_pt{cc}(1)),:);
                tmp_des_level(jP)=dot(normals(pp_idx(1),:),sector_normal);
            end
        end
        des{jR}=tmp_des_level;
    end
    
end
output.des=des;
output.empty_flags=empty_flags;
output.fixed_flags=fixed_flags;
output.issued_flags=issued_flags;
output.pp_idx=pp_idx;
output.point_labels=point_labels;
output.rp=rp;
output.crp2d=crp2d;

end
%%
