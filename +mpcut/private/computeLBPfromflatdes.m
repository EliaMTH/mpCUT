function LBPvalues=computeLBPfromflatdes(descr,hcenter,P)

if numel(P)==1
    P=P*ones(numel(descr.des),1);
end
LBPvalues=zeros(1,numel(P));
LBPvect=cell(1,numel(P));
for j=1:numel(P)
    LBPvect{j}=zeros(P(j),1);
    for k=1:P(j)
        if descr.des{j}(k)>hcenter
            LBPvect{j}(k)=1;
        end
    end
    LBPvalues(j)=sum(LBPvect{j});
end

end