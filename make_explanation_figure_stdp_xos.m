% MAKE_EXPLANATION_FIGURE_STDP_XOS computs example figure of XOS
%
% 2021-2022, Alexander Heimel

par = [];

par.contrast = 0.5;
par.s = 0.6;
par.threshold = 1;

disp('Responses');
minratio = inf;

for threshold = 1
    par.threshold = threshold;
    for s = 0.6
        par.s = s;
        for contrast = 0.5
            par.contrast = contrast;
            
            par.stimoptimal = true;
            par.stimorthogonal = false;
            r_optimal = compute_response(par,false);
            % par.stimoptimal = false;
            % par.stimorthogonal = true;
            % r_orthohonal = compute_response(par,false);
            
            par.stimoptimal = true;
            par.stimorthogonal = true;
            r_plaid = compute_response(par,false);
            
            ratio = r_plaid / r_optimal;
            disp(['Ratio : ' num2str(ratio)]);
            if ratio<minratio % && r_optimal>0.5
                minpar = par;
            end
        end % contrast
    end % s
end % threshold

par = minpar;
par.stimoptimal = true;
par.stimorthogonal = false;
response = compute_response(par,true);

par.stimoptimal = false;
par.stimorthogonal = true;
response = compute_response(par,true);

par.stimoptimal = true;
par.stimorthogonal = true;
response = compute_response(par,true);

function response = compute_response(par,verbose)

t = linspace(0,1,1000);
f = 2; % Hz
pre1 = 0.5;
pre2 = 0.5;

if par.stimoptimal
    pre1 = pre1 + par.contrast*0.5*sin(t *2*pi*f);
    pre2 = pre2 + par.contrast*0.5*sin(t *2*pi*f);
end

if par.stimorthogonal
    pre1 = pre1 + par.contrast*0.5*sin(t *2*pi*f);
    pre2 = pre2 + par.contrast*0.5*sin(t *2*pi*f + pi);
end

% synaptic depp
post1 = pre1./(par.s + pre1);
post2 = pre2./(par.s + pre2);

postsum = post1 + post2;

postrate = thresholdlinear(postsum - par.threshold);

response = mean(postrate);
if verbose
    disp(['Mean rate ' num2str(response)]);
end

if verbose
    figure
    subplot(1,3,1)
    plot(t,pre1,'k-');
    ylim([0 1]);
    ylabel('Input');
    set(gca,'ytick',[0 1]);
    box off
    axis square
    yyaxis right
    plot(t,post1);
    ylim([0 1]);
    ylabel('Output');
    set(gca,'ytick',[0 1]);
    box off
    title('L1');
    xlabel('Time (s)');
    
    subplot(1,3,2)
    plot(t,pre2,'k-');
    ylim([0 1]);
    ylabel('Input');
    set(gca,'ytick',[0 1]);
    box off
    xlabel('Time (s)');
    axis square
    yyaxis right
    plot(t,post2);
    ylim([0 1]);
    ylabel('Output');
    set(gca,'ytick',[0 1]);
    box off
    xlabel('Time (s)');
    title('L2');
    
    subplot(1,3,3)
    yl = par.threshold;
    
    plot(t,(postsum-1)*9+1,'k-');
    title('V');
    ylim([par.threshold-yl par.threshold+yl]);
    ylabel('Input');
    set(gca,'ytick',[1]);
    axis square
    box off
    xlabel('Time (s)');
    
    hold on
    yyaxis right
    plot(t,postrate*9);
    ylim([-yl yl]);
    ylabel('Rate');
    set(gca,'ytick',[0 1]);
    plot(xlim,[0 0],':k');
    
end

plotstimuli = true;
if plotstimuli
    
    c = par.contrast;
    
    
    opt = 0.5 + c*0.5*sin(t *2*pi*f );
    
    imoptimal = repmat(opt,size(opt,2),1);
    figure
    image(imoptimal*255)
    axis image off
    colormap gray
    
    ort = 0.5 + c*0.5*sin(t *2*pi*f + pi);
    imorthogonal = repmat(ort,size(ort,2),1)';
    figure
    image( (imoptimal+imorthogonal-0.5) *255)
    axis image off
    colormap gray
    hold on
    %xyline
    
end
end
