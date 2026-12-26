function A=compute_tr_area(v,f)
A=0;
for j=1:size(f,1)
    vv1=v(f(j,2),:)-v(f(j,1),:);
    vv2=v(f(j,3),:)-v(f(j,1),:);
    A=A+norm(cross(vv1,vv2))/2;
end