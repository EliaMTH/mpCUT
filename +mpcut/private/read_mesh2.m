function [v,f]=read_mesh2(fname)

if strcmp(fname(end-2:end),'off')==0
    [v,f]=read_mesh(fname);
else
    fid = fopen(fname,'r');
    if( fid==-1 )
        error('Can''t open the file.');
    end
    str=fgets(fid);
    str=fgets(fid);
    fclose(fid);
    if strcmp(str(1),'#')==1
        [v,f]=read_off_for_remesh(fname);
    elseif strcmp(str(2),newline)==1 %strcmp(str(1),'')==1 || 
        [v,f]=read_off_for_meshproc(fname);
    else
        [v,f]=read_off(fname);
    end
end

[nr,nc]=size(v);
if nr==3 && nr~=nc
    v=v';
    f=f';
end

end
%%
function [v,f]=read_off_for_meshproc(fname)

% read_off - read data from OFF file.
%
%   [vertex,face] = read_off(filename);
%
%   'vertex' is a 'nb.vert x 3' array specifying the position of the vertices.
%   'face' is a 'nb.face x 3' array specifying the connectivity of the mesh.
%
%   Copyright (c) 2003 Gabriel Peyré


fid = fopen(fname,'r');
if( fid==-1 )
    error('Can''t open the file.');
    return;
end

str = fgets(fid);   % -1 if eof
if ~strcmp(str(1:3), 'OFF')
    error('The file is not a valid OFF one.');    
end

str = fgets(fid);
str = fgets(fid);
[a,str] = strtok(str); nvert = str2num(a);
[a,str] = strtok(str); nface = str2num(a);



[A,cnt] = fscanf(fid,'%f %f %f', 3*nvert);
if cnt~=3*nvert
    warning('Problem in reading vertices.');
end
A = reshape(A, 3, cnt/3);
v= A;
[A,cnt] = fscanf(fid,'%d %d %d %d\n', 4*nface);
if cnt~=4*nface
    warning('Problem in reading faces.');
end
A = reshape(A, 4, cnt/4);
f = A(2:4,:)+1;


fclose(fid);



end

%%
function [v,f]=read_off_for_remesh(fname)

% read_off - read data from OFF file.
%
%   [vertex,face] = read_off(filename);
%
%   'vertex' is a 'nb.vert x 3' array specifying the position of the vertices.
%   'face' is a 'nb.face x 3' array specifying the connectivity of the mesh.
%
%   Copyright (c) 2003 Gabriel Peyré


fid = fopen(fname,'r');
if( fid==-1 )
    error('Can''t open the file.');
    return;
end

str = fgets(fid);   % -1 if eof
if ~strcmp(str(1:3), 'OFF')
    error('The file is not a valid OFF one.');    
end

str = fgets(fid);
str = fgets(fid);
str = fgets(fid);
[a,str] = strtok(str); nvert = str2num(a);
[a,str] = strtok(str); nface = str2num(a);



[A,cnt] = fscanf(fid,'%f %f %f', 3*nvert);
if cnt~=3*nvert
    warning('Problem in reading vertices.');
end
A = reshape(A, 3, cnt/3);
v= A;
[A,cnt] = fscanf(fid,'%d %d %d %d\n', 4*nface);
if cnt~=4*nface
    warning('Problem in reading faces.');
end
A = reshape(A, 4, cnt/4);
f = A(2:4,:)+1;


fclose(fid);



end