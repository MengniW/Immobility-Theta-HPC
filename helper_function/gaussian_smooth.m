function output=gaussian_smooth(input,stdnum)
% Smooth a vector with a one-dimensional Gaussian filter.
if nargin<2
    stdnum=7;
end
if isempty(input) 
    disp('The input is empty!');
else
    n = ndims(input);
    if n>2
        disp('Need to be a vector!');
    elseif sum(isnan(input))>0
        output=nan*ones(size(input));
    else
        [rownum,colnum]=size(input);
        if rownum>1 & colnum>1
            disp('Need to be a vector!');
        else
            z=input(:)';nn=size(z,2);%z is a row vector now
            w = gausswin(stdnum);w=w/sum(w); 
            z=[z,z,z];zfilt = filtfilt(w,1,z);output=zfilt(nn+1:2*nn);
            output=output(:);
        end
    end
end