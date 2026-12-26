function N=compute_normals(v,f)
% Face 2 vertex

N=zeros(size(v,1),3);
Nreg_contributions=zeros(size(v,1),1);
for j=1:size(f,1)
    
    vidx1=f(j,1);
    vidx2=f(j,2);
    vidx3=f(j,3);
    
    v1=v(vidx1,:);
    v2=v(vidx2,:);
    v3=v(vidx3,:);

    tnorm=cross(v2-v1,v3-v2);
    tnorm=tnorm/norm(tnorm);
    
    N(vidx1,:)=N(vidx1,:)+tnorm;
    Nreg_contributions(vidx1)=Nreg_contributions(vidx1)+1;
    N(vidx2,:)=N(vidx2,:)+tnorm;
    Nreg_contributions(vidx2)=Nreg_contributions(vidx2)+1;
    N(vidx3,:)=N(vidx3,:)+tnorm;
    Nreg_contributions(vidx3)=Nreg_contributions(vidx3)+1;
end
N=N./Nreg_contributions;
for j=1:size(N,1)
    N(j,:)=N(j,:)/norm(N(j,:));
end
