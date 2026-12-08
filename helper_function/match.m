function [outputindex,error,valid]=match(template,ruler,fig)

% For each entry in "template", find the closest point in "ruler" and return its
% index as "outputindex". "valid" is a logical mask selecting good matches.
% Mengni Wang, 2022/03/02, UCSD

if nargin<3
    fig=0;
end
if ruler(end)<template(1) | ruler(1)>template(end)
    disp(['Error! Template and ruler are not overlapping!']);
else

template=template(:);ruler=ruler(:);
if size(template(:),1)==1 % when template is only one data point
    [error,outputindex]=min(abs(ruler-template));
else % when template is one vector
    
    template0=template;ruler0=ruler;
    rulerstartid=find(ruler>=template(1),1);    
    if rulerstartid>1
        index1=rulerstartid-(abs(ruler(rulerstartid)-template(1))>abs(ruler(rulerstartid-1)-template(1)));%(abs(ruler(ind)-template(1))<=abs(ruler(ind-1)-template(1)))*ind+(abs(ruler(ind)-template(1))>abs(ruler(ind-1)-template(1)))*(ind-1);
    else
        index1=1;
    end
    ruler=ruler(rulerstartid:end);
    nn1=histcounts(ruler,template);
    nn1=cumsum(nn1);nn1( (nn1==0) )=1;nn1=nn1(:);
    nn2=min(size(ruler,1),nn1+1);
    outputindex=(abs(ruler(nn1)-template(2:end))<=abs(ruler(nn2)-template(2:end))).*nn1+(abs(ruler(nn1)-template(2:end))>abs(ruler(nn2)-template(2:end))).*nn2;
    outputindex=[index1;outputindex+rulerstartid-1];
    error=ruler0(outputindex)-template0;
end
ind=abs(error)>5*mean(diff(ruler));
if sum(ind)>1
    disp(['Removed ',num2str(mean(ind)*100,2),'% points due to large errors! ']);
end
valid=~ind;

if fig==1
    figure;plot(error);
    xlabel('indices');
    ylabel('error');
    title('Please check if match error is sufficiently low!');
end
end