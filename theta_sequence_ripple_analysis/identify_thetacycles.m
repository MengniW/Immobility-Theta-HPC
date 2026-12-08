function thetacycle=identify_thetacycles(reftheta)

% to identify individual theta cycles and select for qualified cycles
% Mengni Wang, 03/02/2022, UCSD
lfpdt=median(diff(reftheta(:,1)));dphase=lfpdt*8*360;
thetaid=find(diff(reftheta(:,4))<-300); % theta cycles separated by theta troughs
thetacycle=[];
for i=1:length(thetaid)-1
    thetacycle(i,1:2)=[thetaid(i)+1,thetaid(i+1)]; % start & end index in EEG data
    thetacycle(i,3)=reftheta(thetacycle(i,2),1)-reftheta(thetacycle(i,1),1);% time length
    a=reftheta(thetacycle(i,1):thetacycle(i,2),:);
    thetacycle(i,4)=max(a(:,3)); % max theta power
    thetacycle(i,5)=sum( diff(a(:,4))>dphase*2.5 | diff(a(:,4))<0 );  % phase not monotonically increasing
    thetacycle(i,6)=(reftheta(thetacycle(i,2),1)+reftheta(thetacycle(i,1),1))/2; % mid time point
    [M,I]=max(a(:,2));% find theta peak
    thetacycle(i,7)=I/size(a,1); % peak as cycle percentile
    thetacycle(i,8)=M-min(a(:,2)); % theta prominence
    [M2,I2]=min(a(:,2));% find theta trough
    thetacycle(i,9)=I2/size(a,1); % trough as cycle percentile
    if size(reftheta,2)>=5
        [Msink,Isink]=min(a(:,5));% find sink
        thetacycle(i,10:11)=[Msink,Isink/size(a,1)];
    end
    if size(reftheta,2)>=6
        [Msource,Isource]=max(a(:,6));% find sink
        thetacycle(i,12:13)=[Msource,Isource/size(a,1)];
    end
end
% qualified cycles: monotonic phase, power > -1, duration 60-200 ms (5-16.7 Hz)
ind= thetacycle(:,5)==0 & thetacycle(:,4)>-1 & thetacycle(:,3)>0.06 & thetacycle(:,3)<0.2;
thetacycle=thetacycle(ind,:);
thetacycle(:,5)=thetacycle(:,9);   % col 5 (0 for all kept cycles) now holds the trough percentile