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
    "categorical","categorical","string","string",...
    "double","double","double",...
    "double","double",...
    "double","double","double","double","double","double",...
    "double","double","logical","logical","double","double",...
    "double","double","double","double","double","double","double",...
    "double","double","double","double","double","double","double",...
    "double","double","double","double"];
tbl = readtable(filename,opts);

% Make summary table
ind = (tbl.stimulation_amplitude_mA>0);
tblsum = grpstats(tbl(ind,:),{'mouse','cellname','stimulation_frequency'},'mean','Datavars',...
    {'series_resistance','capacitance','vm',...
    'short_term_depression','epsc01_amplitude_pA','epsc02_amplitude_pA',...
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

%% Load database for examples
params = ax_default_parameters();
pth = fullfile(params.networkpathbase,'Stxbp1_KO','Data_collection','23.35.07','Databases');
filename = fullfile(pth,'ax_db.mat');
load(filename,'db');

return

%% Find representative example traces
db_examples = db;
db_examples = db_examples(find_record(db_examples,'stimulation_frequency=25'));
db_examples = db_examples(find_record(db_examples,'stimulation_amplitude_mA>40'));
db_examples = db_examples(arrayfun(@(x) ~isempty(x.measures),db_examples));
first_epsc = arrayfun(@(x) x.measures.first_epsc_amplitude_pA,db_examples);
db_examples = db_examples(first_epsc<-500 & first_epsc>-1500);
n = length(db_examples);

figure
n_x = ceil(sqrt(n));
n_y = ceil(n/n_x);
tiledlayout(5,5);

n_het = 0;
n_wt = 0;
val_het = [];
val_wt = [];
for i = 1:length(db_examples)
    measures = db_examples(i).measures;

    ind = find(tbl.mouse==db_examples(i).mouse,1);
    is_het = tbl.is_heterozygous(ind);
    if is_het && measures.short_term_depression>0.25 && measures.short_term_depression<0.6
        %continue % only show wt
        val_het(end+1) = measures.first_epsc_amplitude_pA;
        n_het = n_het + 1;
    elseif ~is_het &&  measures.short_term_depression<0.25 && measures.short_term_depression>-0.2
        continue % only show het
        val_wt(end+1) = measures.first_epsc_amplitude_pA;
        n_wt = n_wt + 1;
    else
        continue
    end
    plot(measures.time_from_trial_start,  measures.current_averaged*1e9)
    ylim([-1.5 1])
    ylabel('Current (pA)')
    title(recordfilter(db_examples(i)),'Fontweight','normal','FontSize',7)

    %    title(num2str(is_het));
    nexttile;
end
disp(n_wt)
disp(n_het)

% examples
% wt:
% mouse=101179,date=20240501,test=035,datatype=ax
%
% het:
% mouse=101185,date=20240508,test=032,datatype=ax


%% Figure 2D. Example traces
figure
axes('Units','centimeters','Position',[2 4 3.5 3]);
hold on;

% wt
record = db(find_record(db,'mouse=101179,date=20240501,test=035,datatype=ax'))
measures = record.measures;
n_pulses = length(measures.pulse_time_from_trial_start);
% block out stimulus artefact
for i=1:n_pulses
    t = measures.pulse_time_from_trial_start(i);
    ind = find(measures.time_from_trial_start>(t-0.0002) & measures.time_from_trial_start<(t+0.0008) )
    measures.current_averaged(ind) = NaN;
end
plot(measures.time_from_trial_start,measures.current_averaged*1e9 + 1.75,'-','color',params.color_wt*0.7)

% het
record = db(find_record(db,'mouse=101185,date=20240508,test=032,datatype=ax'))
measures = record.measures;
n_pulses = length(measures.pulse_time_from_trial_start);
% block out stimulus artefact
for i=1:n_pulses
    t = measures.pulse_time_from_trial_start(i);
    ind = find(measures.time_from_trial_start>(t-0.0002) & measures.time_from_trial_start<(t+0.0008) )
    measures.current_averaged(ind) = NaN;
end
plot(measures.time_from_trial_start,measures.current_averaged*1e9,'-','color',params.color_het*0.7)

line([0.55 0.55],[-0.5 -1.5],'color',[0 0 0],'LineWidth',1); % scale 1 nA
line([0.45 0.55],[-1.5 -1.5],'color',[0 0 0],'LineWidth',1); % scale 0.1 s
ylim([-2 2.5])
xlim([0 0.9])
text(0.5,-1.6,'0.1 s','HorizontalAlignment','center','VerticalAlignment','top','FontSize',8)
text(0.56,-1,'1 nA','HorizontalAlignment','left','VerticalAlignment','middle','FontSize',8)
axis off

h = legend({'WT','HET'},'location','northeast');
set(h,'ItemTokenSize',[10;18])
legend boxoff

if savefigs
    exportgraphics(gca,'fig2d.pdf');
end


%% Supplementary Figure 1A Series resistance
% Make summary table
ind = (tbl.stimulation_amplitude_mA>0);
tblcell = grpstats(tbl(ind,:),{'mouse','cellname'},'mean','Datavars',...
    {'series_resistance','capacitance','vm',...
    'is_heterozygous','is_wildtype'});
ivt_graph({tblcell.mean_series_resistance(logical(tblcell.mean_is_wildtype)),...
    tblcell.mean_series_resistance(logical(tblcell.mean_is_heterozygous))},[],...
    'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,'fontsize',fontsize,...
    'points_shiftx',-0.2,...
    'xticklabels',{'WT','HET'},'showpoints',1,...
    'rotate_xticklabels',0);
ylabel('Series resistance (M\Omega)','FontName','helvetica');
set(gca,'units','centimeters','position',[3 4 2 3]);
if savefigs
    exportgraphics(gca,'supfig1a.pdf');
end

%% Figure Extended Capacitance
% Make summary table
ind = (tbl.stimulation_amplitude_mA>0);
tblcell = grpstats(tbl(ind,:),{'mouse','cellname'},'mean','Datavars',...
    {'series_resistance','capacitance','vm',...
    'is_heterozygous','is_wildtype'});
ivt_graph({tblcell.mean_capacitance(logical(tblcell.mean_is_wildtype)),...
    tblcell.mean_capacitance(logical(tblcell.mean_is_heterozygous))},[],...
    'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,'fontsize',fontsize,...
    'points_shiftx',-0.2,...
    'xticklabels',{'WT','HET'},'showpoints',1,...
    'rotate_xticklabels',0);
ylabel('Capacitance (pF)');
set(gca,'units','centimeters','position',[3 4 2 3]);
if savefigs
    exportgraphics(gca,'fig.pdf');
end

%% Figure Extended Vm
% Make summary table
ind = (tbl.stimulation_amplitude_mA>0);
tblcell = grpstats(tbl(ind,:),{'mouse','cellname'},'mean','Datavars',...
    {'series_resistance','capacitance','vm',...
    'is_heterozygous','is_wildtype'});
ivt_graph({tblcell.mean_capacitance(logical(tblcell.mean_is_wildtype)),...
    tblcell.mean_capacitance(logical(tblcell.mean_is_heterozygous))},[],...
    'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,'fontsize',fontsize,...
    'points_shiftx',-0.2,...
    'xticklabels',{'WT','HET'},'showpoints',1,...
    'rotate_xticklabels',0);
ylabel('Capacitance (pF)');
set(gca,'units','centimeters','position',[3 4 2 3]);
if savefigs
    exportgraphics(gca,'fig.pdf');
end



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
left = 2;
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
disp(['Wald z-test p = ' num2str(p(3),3) ', z =  ' num2str(z(3),3)])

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

ivt_graph({wt,het},[],...
    'style','level',...
    'errorbars','sem','errorbars_sides','both',...
    'color',{params.color_wt,params.color_het},'spaced',3,...
    'barwidth',0.3,...
    'points_shiftx',-0.2,...
    'showpoints',1,...
    'fontsize',9,'axishandle',gca,...
    'test','ranksum','signif_y',[2 1]);
ylabel('Short-term depression')
title([num2str(freq) ' Hz'],'FontWeight','normal')
ylim([-0.6 1.1])
set(gca,'xtick',[1 2],'xticklabels',{'WT','HET'})
end