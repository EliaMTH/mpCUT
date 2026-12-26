function ws=gauss_filter(pp,center,sigx,sigy,cw_ang)
    
    a=(cos(cw_ang)^2)/(2*sigx^2)+(sin(cw_ang)^2)/(2*sigy^2);
    b=(-sin(2*cw_ang))/(4*sigx^2)+(sin(2*cw_ang))/(4*sigy^2);
    c=(sin(cw_ang)^2)/(2*sigx^2)+(cos(cw_ang)^2)/(2*sigy^2);
    
    x0=center(1)+zeros(size(pp,1),1);%repmat(center(1),size(pp,1),1);
    y0=center(2)+zeros(size(pp,1),1);%repmat(center(2),size(pp,1),1);
    x=pp(:,1);
    y=pp(:,2);
    
    
    ws=exp(-(a*(x-x0).^2+2*b*(x-x0).*(y-y0)+c*(y-y0).^2));
    
    
end


% function ws=gauss_filter(pp,center,sig)
%     ws=exp((-(pp(:,1)-center(1)*ones(size(pp(:,1)))).^2-(pp(:,2)-center(2)*ones(size(pp(:,2)))).^2)/(2*sig^2));
% end