%MODEL_DIRECTION_SELECTIVITY
%
% implementation of model of Lien & Scanziani, 2018 for cortical direction
% selectivity
%
% 2021, Alexander Heimel

%%

% for t = 1:100
% [x,y] = meshgrid(1:30,1:30)
% phi  = pi/4;
% tau = 10;
% im = sin(  x * cos(phi) + y* sin(phi) + t*2*pi/tau);
% 
% imagesc(im)
% axis image off
% colormap gray
% pause(0.01)
% end

%%
phi = pi/2*5;
computeresponses( 7,phi,true);   % sustained 7x longer decay than transient
computeresponses( 1,phi,true);   % sustained decay as long as transient decay

return  
%%
f = 7; % 0.2

phi = linspace(-pi,pi,50);
for i = 1:length(phi)
    [f0(i),f1(i),f1df0(i)]  = computeresponses( f,phi(i),false);
end
figure
plot(phi/pi*180,f0/max(f0),'-')
hold on
yl = ylim;
ylim([0 yl(2)]);
xlim([-180 180]);
set(gca,'xtick',-180:90:180)
xlabel('Direction (deg)');
ylabel('Normalized rate');
axis square
box off
[osi,dsi] = compute_orientation_selectivity_index(phi/pi*180,f0)
title('Lien & Scanziani','FontWeight','normal');

function [f0,f1,f1df0]  = computeresponses( f,phi,verbose)
if nargin<3 || isempty(verbose)
    verbose = false;
end

% Lien & Scanziani, 2018
% period is 10 tau
% fast decay 1 tau
% sustained decay 3.5 tau

p = 10; % period in tau

dt = 0.5; % transient decay in tau
ds = f*dt; % sustained decay in tau

delta = 0.001; % s
t = 0:delta:p; % time in tau (1 period)
impulset = exp(-t/dt);
impulset = impulset/sum(impulset);
impulses = exp(-t/ds);
impulses = impulses/sum(impulses);


t = 0:delta:5*p; % time in tau (3 period)
n = 2;
theta = 0.5;
inputs = 1*thresholdlinear(-theta+sin(t/p*2*pi  )).^n;% + thresholdlinear(-0.7+sin(t/p*2*pi + pi*sin(phi)));
inputt = 1*thresholdlinear(-theta+sin(t/p*2*pi + pi/2*sin(phi) + pi)).^n;
inputt = inputt + 1*thresholdlinear(-theta+sin(t/p*2*pi + pi/2*sin(phi+pi/2) )).^n; % for ori tuning

rs = conv(inputs,impulses);
rs = rs(1:length(t));
rs = rs / max(rs);

rt = conv(inputt,impulset);
rt = rt(1:length(t));
rt = rt / max(rt);

inputc = rs + rt ;
rc = thresholdlinear(inputc-1).^2  ;

f1 = abs(sum(rc.*exp(1i*t/p*2*pi)))/length(t)*2;
f0 = mean(rc);
f1df0 = f1/f0;

if verbose
    figure;
    subplot(2,1,1);
    hold on
    plot(t,rs);
    plot(t,rt);
    hold off
    
    subplot(2,1,2);
    plot(t,inputc)
    hold on
    plot(t,rc);
    hold off
    
    disp(['phi = ' num2str(phi/pi*180) ' deg, F0 = ' num2str(f0,2) ', F1 = ' num2str(f1,2) ', F1/F0 = ' num2str(f1df0,2)]);
end

end
