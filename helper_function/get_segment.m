function segment=get_segment(data)
% this function is to find segments where the value of input data is consistently 1
%-------------------------------------------------------------------------------
segment=[];startind=[];endind=[];
ind=data==1;
dif=diff(ind);
dif(end+1)=0;%dif(end);
startind=find(dif==1)+1;
endind=find(dif==-1);
startind=startind(startind<=length(data));

if (~isempty(startind)) & (~isempty(endind))
if startind(1)>endind(1)
    startind=[1;startind];
end
if startind(end)>endind(end)
    endind=[endind;length(dif)];
end
segment=[startind,endind,endind-startind+1];

elseif (isempty(startind)) & (~isempty(endind))
    startind=1;
    segment=[startind,endind,endind-startind+1];

elseif (~isempty(startind)) & (isempty(endind))
    endind=length(dif);
    segment=[startind,endind,endind-startind+1];
end