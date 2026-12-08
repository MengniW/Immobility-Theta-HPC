function [mu,r,err]=circ_meand(alpha)

% input & output in degree instead of rad
if ~isempty(alpha)
    alpha=alpha(~isnan(alpha));
    alpha=alpha*pi/180;
    [mu,r] = circ_mean(alpha);
    mu=mu*180/pi;
    mu=mu+(mu<0)*360-(mu>=360)*360;
    [~, err] = circ_std(alpha);
    err=err*180/pi;
    %err=rem(err*180/pi,360);
else
    mu=nan;r=nan;err=nan;
end