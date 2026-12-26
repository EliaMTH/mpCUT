function [vdir,Rpp,Mrot,sampled_plane]=find_fitting_plane2(pp,center,Normalv)

if exist('center','var')==0
    center=mean(pp);
elseif numel(center)==0
    center=mean(pp);
end

pp=pp-repmat(center,size(pp,1),1);

ftype=fittype('-p01*x-p10*y-p00',...
    'independent',{'x','y'},'dependent','z');
if exist('Normalv','var')==0
    [vdir,Rpp,Mrot,sampled_plane,pfit,approx_err]=find_fitting_surf(pp,ftype);
    [vdir2,Rpp2,Mrot2,sampled_plane2,pfit2,approx_err2]=find_fitting_surf(pp*matrixrot3D('y',pi/2)',ftype);
else
    [vdir,Rpp,Mrot,sampled_plane,pfit,approx_err]=...
        find_fitting_surf_normalCheck(pp,ftype,Normalv);
    [vdir2,Rpp2,Mrot2,sampled_plane2,pfit2,approx_err2]=...
        find_fitting_surf_normalCheck(pp*matrixrot3D('y',pi/2)',ftype,Normalv*matrixrot3D('y',pi/2)');
end

if approx_err>approx_err2
    
    Mrot=matrixrot3D('y',pi/2)'*Mrot2;
    Rpp=Rpp2;
    
    vdir=matrixrot3D('y',pi/2)'*vdir2;
    sampled_plane=sampled_plane2*matrixrot3D('y',-pi/2)';
    
end

Rpp=Rpp+repmat(center,size(pp,1),1);
sampled_plane=sampled_plane+repmat(center,size(pp,1),1);

end
%%
function [vdir,Rpp,Mrot,sampled_plane,pfit,approx_err]=find_fitting_surf(pp,ftype)

pfit=fit([pp(:,1),pp(:,2)],pp(:,3),ftype,'startpoint',[0,0,0]);
plane_zcoord=feval(pfit,pp(:,1),pp(:,2));
vdir=[pfit.p01,pfit.p10,1]';
vdir=vdir/norm(vdir);
% Add check if z component is 0
Mrot=[null(vdir'),vdir];
if det(Mrot)<0
    Mrot(:,2)=-Mrot(:,2);
end
Rpp=pp*Mrot;

sampled_plane=[pp(:,1),pp(:,2),plane_zcoord];
approx_err=norm(plane_zcoord-pp(:,3));

end
%%
function [vdir,Rpp,Mrot,sampled_plane,pfit,approx_err]=find_fitting_surf_normalCheck(pp,ftype,Normalv)

pfit=fit([pp(:,1),pp(:,2)],pp(:,3),ftype,'startpoint',[0,0,0]);
plane_zcoord=feval(pfit,pp(:,1),pp(:,2));
vdir=[pfit.p01,pfit.p10,1]';
vdir=vdir/norm(vdir);

if dot(vdir',Normalv)<0
    vdir=(vdir'*[-1 0 0; 0 -1 0;0 0 -1])';
end

% Add check if z component is 0
Mrot=[null(vdir'),vdir];
if det(Mrot)<0
    Mrot(:,2)=-Mrot(:,2);
end
Rpp=pp*Mrot;



sampled_plane=[pp(:,1),pp(:,2),plane_zcoord];
approx_err=norm(plane_zcoord-pp(:,3));

end
