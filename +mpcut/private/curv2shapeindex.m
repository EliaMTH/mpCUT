function siv=curv2shapeindex(inp1,inp2)
if nargin==1
    Cmin=inp1.Cmin;
    Cmax=inp1.Cmax;
elseif nargin==2
    Cmin=inp1;
    Cmax=inp2;
    tval=Cmax-Cmin; % Check if Cmin and Cmax are inputted correctly
    nupsi=sum(tval<0);
    if nupsi>0
        warning('There are %d pt(s) value over %d in which Cmin>Cmax. Please doublecheck!',nupsi,numel(tval));
    end
else
    error('Input only c from fast_curv or Cmin and Cmax')
end

siv=(2/pi)*atan((Cmin+Cmax)./(Cmin-Cmax));
