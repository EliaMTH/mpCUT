function [regrxyz,R,rot_main_dir]=regrplane(xyz,main_dir)
%Outputs are regerxyz (regressed points) and vdir (directional vector of
%plane of regression

x=xyz(:,1);
y=xyz(:,2);
z=xyz(:,3);
X=[ones(size(x)) x y];
b=regress(z,X);
n=[b(2) b(3) -1];
v1=[1 0 b(2)];
v2=cross(v1,n);
R=[v1/norm(v1); v2/norm(v2); n/norm(n)]';

if det(R)~=-1  
    R=R(:,[2,1,3]);
end

regrxyz=xyz*R;
% vdir=n/norm(n);
rot_main_dir=main_dir*R;
% figure
% hold on
% drawplane(xyz(1,:),vdir)
% plotpoints(xyz)
% axis equal

end