function [qp,qp_initial_sample,sinfo]=find_query_points2(v,f,Rpunctsignal,nit,nsamples,seed)
%FIND_QUERY_POINTS2  find_query_points2 of mpCUT_DEFINITIVE/mpCUT_tools, with the mesh passed in.
%   Changes, none of them in the computation: the mesh (v, f) is passed instead of the file name;
%   the Poisson-disk sampling is poissondisk_sampling_matlab with the given seed, in place of the
%   MeshLab call (D8, block B2 of piano_rilascio.md); the 'verbose' plots are removed. The third
%   output is the info of the sampling. The shifting loop and its subfunctions are unchanged, but for
%   one guard: a sample with no vertex within R takes the branch of the original for neighbourhoods
%   with fewer than 3 points instead of erroring on Normals(pp_idx{j}(1),:) (Labeled Facets).

Rpimove=Rpunctsignal/2;

fprintf('Computing normals... ');
tic
Normals=compute_normals(v,f);
fprintf('Done! (%f seconds)\n',toc);

%% Poisson Sampling
fprintf('Number of sampled estimated: %d\n \n',nsamples);
[qp,sinfo]=poissondisk_sampling_matlab(v,f,nsamples,struct('seed',seed));
qp_initial_sample=qp;
nsamples=size(qp,1);
disp(' ')
disp(['Actual number of points sampled: ',num2str(nsamples)]);
disp(' ')

%% Shifting points
disp('Moving sampled points...')

allow_check=1;
unlocated_idx=ones(1,size(qp,1));
unlocated_recount=[0,0,0];
qpbackup{allow_check}=qp;
for j=1:nit
    allow_check=allow_check+1;
    fprintf('Log of shift iteration nbr %d... ',j);
    tic
    [qp,unlocated_idx]=pi_move_pt_it(qp,v,Normals,Rpimove,unlocated_idx);
    fprintf('Done! (%f seconds)\n',toc);
    qpbackup{allow_check}=qp;
    unlocated_recount(allow_check)=sum(unlocated_idx);
    %
    if allow_check==3
        tic
        disp('Cleaning recurrent points... ');
        %%
        unlocated_rec_bck=sum(unlocated_idx);
        [qp,unlocated_idx,periodic_points_nbr]=check_recurrent_position(qpbackup,unlocated_idx);
        %%
        if periodic_points_nbr>0
            fprintf('%d of %d recurrent points detected (in %f s) \n',...
                periodic_points_nbr,unlocated_rec_bck,toc);
        else
            disp('No recurrent points detected.')
        end
        if unique(unlocated_recount)==sum(unlocated_idx)
            disp('Checking if there are repeated positions...')
            unlocated_rec_bck=sum(unlocated_idx);
            [qp,unlocated_idx,fake_unlocated_points]=...
                check_uniqueness_position(qpbackup,unlocated_idx);
            if fake_unlocated_points>0
                fprintf('Actually, there are only %d unique points (instead of %d).\n',...
                    sum(unlocated_idx),unlocated_rec_bck);
                fprintf('Of these, only %d are left to allocate.\n',...
                sum(unlocated_idx));
            else
                disp('All the points are behaving correctly.');
            end
        end
        qpbackup{1}=qp;
        allow_check=1;
        unlocated_recount(1)=sum(unlocated_idx);
    end
    %
    
    if sum(unlocated_idx)==0
        disp('All points are fixed, the cycle is stopped.')
        break;
    else
        fprintf('There are still %d unlocated samples.',sum(unlocated_idx));
    end
    disp(' ');
    disp(' ');
end

if sum(unlocated_idx)>0
    fprintf('Of %d points, only ',size(qp,1));
    qp=qp(unlocated_idx==0,:);
    fprintf('%d are located, the other %d are removed.\n',size(qp,1),sum(unlocated_idx));
end
fprintf('Of %d points, only ',size(qp,1));
qp=unique(qp,'rows');
fprintf('%d of them are unique.\n',size(qp,1));

end

%%
%% Main Subfunctions
%%
function [qp,unlocated_idx]=pi_move_pt_it(qp,v,Normals,Rpimove,unlocated_idx)
qp_backup=qp;

[pp_idx,pp_dist]=rangesearch(v,qp,Rpimove*2);
[pp_idx,pp_dist]=RemoveMultipleClusters(v,qp,pp_idx,pp_dist,Rpimove*2);

vset=cell(1,numel(pp_idx));
Normalsset=vset;

for j=1:numel(pp_idx)
    vset{j}=v(pp_idx{j},:);
    if ~isempty(pp_idx{j})   % guard: no vertex within R -> fewer than 3 points below, the qp stays
        Normalsset{j}=Normals(pp_idx{j}(1),:);
    end
end


parfor j=1:numel(pp_idx)
    if unlocated_idx(j)==1
        tpp=vset{j};%(pp_idx{j},:);
        if size(tpp,1)<3
            unlocated_idx(j)=0;
            disp('Not uniform sampling, leaving a bad qp.')
        else
            [~,Rpp_pi,~]=find_fitting_plane2(tpp,[],Normalsset{j});%Normals(pp_idx{j}(1),:));

            Rpp=Rpp_pi(pp_dist{j}<=Rpimove,:);
            if numel(Rpp)==0
                Rpp=Rpp_pi;
                disp('Using double Rpimove');
            end
            qp(j,:)=vset{j}((find(Rpp(:,3)==min(Rpp(:,3)),1)),:);%v(pp_idx{j}(find(Rpp(:,3)==min(Rpp(:,3)),1)),:);
            if norm(qp(j,:)-qp_backup(j,:))==0
                unlocated_idx(j)=0;
            end
        end
    end
end

end

%%
function [qp,unlocated_idx,periodic_points_nbr]=check_recurrent_position(qpbackup,unlocated_idx)

s1=qpbackup{1}(unlocated_idx==1,:);
s2=qpbackup{2}(unlocated_idx==1,:);
s3=qpbackup{3}(unlocated_idx==1,:);

chk=vecnorm((s1-s3)');
periodic_points_nbr=sum(chk==0);

if periodic_points_nbr>0

    qp_untouched=qpbackup{3}(unlocated_idx==0,:);
    
    qp_in_movement=s3(chk~=0,:);
    
    qp_recurrent=[s1(chk==0,:);s2(chk==0,:)];
    qp_recurrent=unique(qp_recurrent,'rows');
    
    qp=[qp_untouched;qp_recurrent;qp_in_movement];
    
    unlocated_idx=zeros(1,size(qp,1));
    unlocated_idx((1+end-size(qp_in_movement,1)):end)=1;    
else
    qp=qpbackup{3};
end

end
%%
function [qp,unlocated_idx,fake_unlocated_points]=check_uniqueness_position(qpbackup,unlocated_idx)


% s1=unique(qpbackup{1}(unlocated_idx==1,:),'rows');
s2=unique(qpbackup{2}(unlocated_idx==1,:),'rows');
s3=unique(qpbackup{3}(unlocated_idx==1,:),'rows');


ss=s2==s3;%unique([s1;s2;s3],'rows');
ss=sum(ss,2);
fake_unlocated_points=sum(ss==3);
if fake_unlocated_points>0
    
    qp_top=qpbackup{3}(unlocated_idx==0,:);
    qp_not_unique_but_fixed=s2(ss==3,:);
    qp_unlocated=s2(ss~=3,:);
    qp=[qp_top;qp_not_unique_but_fixed;qp_unlocated];
    
    unlocated_idx=[zeros(1,size(qp_top,1)),zeros(1,sum(ss==3)),ones(1,sum(ss~=3))];
else
    qp=qpbackup{3};
end

end







