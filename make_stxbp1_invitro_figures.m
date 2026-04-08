% make_stxbp1_slice_figures
%
% sheetname 2404_5 has file info at wrong position
%
% 2024-2026, Alexander Heimel

params = ax_default_parameters(); %#ok<*UNRCH>
fontsize = 9;
savefigs = false;

% Read table
database_path = fullfile(fileparts(mfilename('fullpath')),'Databases');
filename = fullfile(database_path,'measurements.xlsx');
opts = detectImportOptions(filename);
opts.VariableTypes = [...
    "categorical","categorical","string","string","double","double",...
    "double","double","double","double","double","double",...
    "double","double","logical","logical","double","double",...
    "double","double","double","double","double","double","double",...
    "double","double","double","double","double","double","double",...
    "double","double","double","double"];
tbl = readtable(filename,opts);

% Make summary table
ind = (tbl.stimulation_amplitude_mA>0);
tblsum = grpstats(tbl(ind,:),{'mouse','cellname','stimulation_frequency'},'mean','Datavars',...
    {'short_term_depression','epsc01_amplitude_pA','epsc02_amplitude_pA',...
    'epsc03_amplitude_pA','epsc04_amplitude_pA','epsc05_amplitude_pA',...
    'epsc06_amplitude_pA','epsc07_amplitude_pA','epsc08_amplitude_pA',...
    'epsc09_amplitude_pA','epsc10_amplitude_pA',...
    'epsc01_amplitude_norm','epsc02_amplitude_norm',...
    'epsc03_amplitude_norm','epsc04_amplitude_norm','epsc05_amplitude_norm',...
    'epsc06_amplitude_norm','epsc07_amplitude_norm','epsc08_amplitude_norm',...
    'epsc09_amplitude_norm','epsc10_amplitude_norm','is_heterozygous','is_wildtype'});


msk_het = (tblsum.mean_is_heterozygous==1);
msk_wt = (tblsum.mean_is_wildtype==1);

%% Make table for modeling
tblmodel = table( ...
    'Size', [0 5], ...
    'VariableTypes', {'categorical','categorical','double','double','double'}, ...
    'VariableNames', {'cellname','genotype','stimulation_frequency','stim','nepsc'} );

tblmodel.genotype = categorical({}, {'WT','HET'});
tblmodel.cellname = categorical({}, categories(tblsum.cellname));

for c = 1:height(tblsum)
    genotype = categorical(tblsum.mean_is_heterozygous(c), [0 1], ["WT","HET"]);
    for i = 1:10
        nepsc = tblsum.(['mean_epsc' num2str(i,'%02d') '_amplitude_norm'])(c);
        tblmodel(end+1,:) = { tblsum.cellname(c),genotype,tblsum.stimulation_frequency(c),i,nepsc}; %#ok<SAGROW>
    end
end

return

%% LME
% lme = fitlme(tblmodel,'nepsc ~ stim*genotype + (1|cellname)') 
% msk_het = (tblmodel.genotype=="HET");
% msk_wt = (tblmodel.genotype=="WT");
% figure
% hold on
% plot(tblmodel.stim(msk_het),tblmodel.nepsc(msk_het),'.','Color',params.color_het)
% plot(tblmodel.stim(msk_wt)+0.1,tblmodel.nepsc(msk_wt),'.','Color',params.color_wt)
% [beta, names] = fixedEffects(lme);
% stim = 1:10;
% plot(stim,beta(1) + 0       +beta(3)*stim,'-','Color',params.color_het)
% plot(stim,beta(1) + beta(2) + (beta(3)+beta(4))*stim,'-','Color',params.color_wt)

%% Figure 2E. First EPSC amplitude
freq = 25;
crit = tblsum.stimulation_frequency==freq;
msk_het = (tblsum.mean_is_heterozygous==1);
msk_wt = (tblsum.mean_is_wildtype==1);
yhet = tblsum.mean_epsc01_amplitude_pA(crit & msk_het)/1000;
ywt = tblsum.mean_epsc01_amplitude_pA(crit & msk_wt)/1000;
ivt_graph({-ywt,-yhet},[],...
    'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,'fontsize',fontsize,...
    'points_shiftx',-0.2,...
    'xticklabels',{'WT','HET'},'showpoints',1,...
    'rotate_xticklabels',0);
ylabel('First EPSC amplitude (nA)');
set(gca,'units','centimeters','position',[3 4 2 3]);
if savefigs
    exportgraphics(gca,'fig2e.pdf');
end

%% Figure 2F. EPSC vs stimulus at 25 Hz
figure
left = 1;
w = 1.5;
gap = 0.3;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 10;
plot_epsc_vs_pulse(freq,tblsum,tblmodel,params);
legend off

left = left + w + gap;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 25;
plot_epsc_vs_pulse(freq,tblsum,tblmodel,params);
legend off
set(gca,'YTick',[],'YColor','none')

left = left + w + gap;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 40;
plot_epsc_vs_pulse(freq,tblsum,tblmodel,params);
set(gca,'YTick',[],'YColor','none')


if savefigs
    exportgraphics(gcf,'fig2f.pdf');
end


%% Figure 2G. STD for different frequencies 
freq = 25;
figure
left = 1;
w = 1.5;
gap = 0.3;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 10;
plot_std(freq,tblsum,params);

left = left + w + gap;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 25;
plot_std(freq,tblsum,params);
legend off
set(gca,'YTick',[],'YColor','none')

left = left + w + gap;
axes('Units','centimeters','Position',[left 4 w 3]);
freq = 40;
plot_std(freq,tblsum,params);
set(gca,'YTick',[],'YColor','none')

if savefigs
    exportgraphics(gcf,'fig2g.pdf');
end


%% Helper functions

function plot_epsc_vs_pulse(freq,tblsum,tblmodel,params) %#ok<*DEFNU>
crit = tblsum.stimulation_frequency==freq;
msk_het = (tblsum.mean_is_heterozygous==1);
msk_wt = (tblsum.mean_is_wildtype==1);
het_y = [];
het_x = [];
wt_y = [];
wt_x = [];
for i=1:10
    vals = tblsum.(['mean_epsc' num2str(i,'%02d') '_amplitude_norm'])(msk_het & crit);
    het_y = [het_y; vals];
    het_x = [het_x; i*ones(size(vals))];
    vals = tblsum.(['mean_epsc' num2str(i,'%02d') '_amplitude_norm'])(msk_wt & crit);
    wt_y = [wt_y; vals];
    wt_x = [wt_x; i*ones(size(vals))];
end
h = ivt_graph({het_y,wt_y},{het_x,wt_x},'style','xy', ...
    'errorbars','sem',...
    'errorbars_sides','both',...
    'showpoints',2,'fontsize',9,'markersize',2,...
    'color',{params.color_het,params.color_wt },...
    'test','none','axishandle',gca);
set(gca,'XTick',1:3:10)
%set(gca,'units','centimeters','position',[3 4. 3 3]);
ylabel('EPSC amplitude (norm)')
xlabel('Pulse')
title([num2str(freq) ' Hz'],'FontWeight','normal')
ylim([0 1.2]);
lgd = legend('HET','WT','location','SouthWest');
legend boxoff
lgd.AutoUpdate = 'off';  

% Model
msk = (tblmodel.stimulation_frequency==freq & ~isnan(tblmodel.nepsc));
G = double(tblmodel.genotype(msk) == 'HET');  % 0 = WT, 1 = HET
stim = tblmodel.stim(msk);
y    = tblmodel.nepsc(msk);

% Non-linear fixed effects model (deprecated)
% modelfun = @(beta,stim) ...
%     (beta(1) + beta(3).*G) + ( 1 - beta(1) - beta(3).*G) .* exp(- (stim(:,1)-1) ./ (beta(2)));
% beta0 = [0.8 3 0 ];   % initial fixed effects
% mdl = fitnlm(stim, y, modelfun, beta0);
% beta = mdl.Coefficients.Estimate;

% Non-linear mixed effects model
grp  = findgroups(tblmodel.cellname(msk));        % grouping variable for random effect
modelfun = @(beta,x) ...
    beta(:,1) + (1 - beta(:,1)) .* exp(-(x - 1) ./ beta(:,2));
n = numel(y);
FE = zeros(2,3,n);
for i = 1:n
    FE(:,:,i) = [1 0 G(i);   % a = beta1 + beta3*G
                 0 1 0   ];  % b = beta2
end
RE = [1; 0];  % Random effects: one random effect per cell, acting only on a
beta0 = [0.8 3 0];   % initial values for [a_WT, b, delta_a_HET]
[beta,~,stats,~] = nlmefit( ...
    stim, y, grp, [], modelfun, beta0, ...
    'FEObsDesign', FE, ...
    'REConstDesign', RE);
% Approximate Wald z-tests / p-values for fixed effects
z = beta(:) ./ stats.sebeta(:);
p = 2*(1 - normcdf(abs(z)));
results = table(beta(:), stats.sebeta(:), z, p, ...
    'VariableNames', {'Estimate','SE','z','p'}, ...
    'RowNames', {'a_WT','b','delta_a_HET'});
disp(results)

% Plot model
stim = (1:10)';
G = 0;
modelfun = @(beta,stim) ...
    (beta(1) + beta(3).*G) + ( 1 - beta(1) - beta(3).*G) .* exp(- (stim(:,1)-1) ./ (beta(2)));
 plot(stim,modelfun(beta,stim),'-','Color',params.color_wt*0.3)
G = 1;
modelfun = @(beta,stim) ...
    (beta(1) + beta(3).*G) + ( 1 - beta(1) - beta(3).*G) .* exp(- (stim(:,1)-1) ./ (beta(2)));
 plot(stim,modelfun(beta,stim),'-','Color',params.color_het*0.5)

sigstar({5.5},p(3));
end


function plot_std(freq,tblsum,params)
crit = tblsum.stimulation_frequency==freq;
msk_het = (tblsum.mean_is_heterozygous==1);
msk_wt = (tblsum.mean_is_wildtype==1);
het = tblsum.mean_short_term_depression(msk_het & crit);
wt = tblsum.mean_short_term_depression(msk_wt & crit );

ivt_graph({het,wt},[],...
        'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,...
    'points_shiftx',-0.2,...
    'showpoints',1,...
    'fontsize',9,'axishandle',gca,...
    'test','ranksum','signif_y',[2 1]);
ylabel('Short term depression')
title([num2str(freq) ' Hz'],'FontWeight','normal')
ylim([-0.6 1.1])
set(gca,'xtick',[1 2],'xticklabels',{'WT','HET'})
end