function h=plot_mesh_color(v,f,cc)

if length(cc) == length(f)
    if size(cc,2)~=1
        cc=cc';
    end
    if size(f,2)~=3
        f=f';
    end

    vColList = [f(:,1) cc; f(:,2) cc; f(:,3) cc];

    [v_idx, col_idx] = unique(vColList(:,1));
    
    cc = zeros(size(v,1),1);
    cc(v_idx) = vColList(col_idx,2);

else
    if size(cc,1)~=size(v,1)
        cc=cc';
    end
end

o.face_vertex_color=cc;
h=plot_mesh(v,f,o);

if size(cc,2)==1
    colormap parula
end
end
