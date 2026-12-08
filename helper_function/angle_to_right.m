function angle=angle_to_right(coordinates)

% this function is to calculate angles in [0, 360) degrees between the input: n-by-2 coordinates,
% (each row is coordinate in two-dimensional plane) from direction (1,0)
% anti-clockwise in corresponding rows.
% Mengni Wang, 3/15/2022, UCSD

if size(coordinates,2)~=2
    disp('Error! Input of angle_to_right function should be in n-by-2!');
else
    n=size(coordinates,1);
    refvec=[ones(n,1),zeros(n,1)];
    angle=acosd(dot(coordinates,refvec,2)./vecnorm(coordinates,2,2));
    angle(coordinates(:,2)<0)=360-angle(coordinates(:,2)<0);
    angle(isnan(angle))=0;
end