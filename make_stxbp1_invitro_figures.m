% make_stxbp1_slice_figures
%
% sheetname 2404_5 has file info at wrong position
%
% 2024-2026, Alexander Heimel

params = ax_default_parameters(); %#ok<*UNRCH>

% Read table
database_path = fullfile(fileparts(mfilename()),'Databases');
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

return

%% Scatter plots
figure;
subplot(2,2,1);
histogram([tbl.first_epsc_amplitude_pA],100);
ylabel('EPSC amplitude (pA)');

subplot(2,2,2);
scatter([tbl.first_epsc_amplitude_pA],[tbl.short_term_depression]);
xlabel('First EPSC ampl. (pA)');
ylabel('Short term depression');

subplot(2,2,3);
scatter([tbl.median_epsc_amplitude_pA],[tbl.median_trough_time]);
xlabel('Median EPSC ampl. (pA)');
ylabel('Trough time');

subplot(2,2,4);
scatter([tbl.rms_pA],[tbl.median_epsc_amplitude_pA]);
xlabel('RMS (pA)');
ylabel('Median EPSC ampl. (pA)');


% subplot(2,2,4)
% scatter([tbl.short_term_depression_excel],[tbl.short_term_depression]);
% xlabel('STD Excel');
% ylabel('STD Matlab');
% xyline;


%% Figure 1. Comparisons for all frequencies
ind = (tbl.stimulation_amplitude_mA>0);
tblsum = grpstats(tbl(ind,:),{'mouse','cellname','stimulation_frequency'},'mean','Datavars',...
    {'short_term_depression','epsc01_amplitude_pA','epsc02_amplitude_pA',...
    'epsc03_amplitude_pA','epsc04_amplitude_pA','epsc05_amplitude_pA',...
    'epsc06_amplitude_pA','epsc07_amplitude_pA','epsc08_amplitude_pA',...
    'epsc09_amplitude_pA','epsc10_amplitude_pA',...
    'epsc01_amplitude_norm','epsc02_amplitude_norm',...
    'epsc03_amplitude_norm','epsc04_amplitude_norm','epsc05_amplitude_norm',...
    'epsc06_amplitude_norm','epsc07_amplitude_norm','epsc08_amplitude_norm',...
    'epsc09_amplitude_norm','epsc10_amplitude_norm','is_heterozygous','is_wildtype'})

ind_het = (tblsum.mean_is_heterozygous==1);
ind_wt = (tblsum.mean_is_wildtype==1);

figure;
freqs = [10,25,40];
h = [];
for p=1:3

    h(p) = subplot(2,3,p)
    crit = tblsum.stimulation_frequency==freqs(p);
    het = tblsum.mean_short_term_depression(ind_het & crit);
    wt = tblsum.mean_short_term_depression(ind_wt & crit );
    ivt_graph({het,wt},[],'style','bar','errorbars','sem',...
        'xticklabels',{'HET','WT'},'axishandle',h(p),'test','ranksum',...
        'color',{params.color_het,params.color_wt},'spaced',3);
    ylabel('Short term depression')
    title([num2str(freqs(p)) ' Hz'])
    ylim([-1 1])

    h(3+p)= subplot(2,3,3+p)
    crit = (tblsum.stimulation_frequency==freqs(p));
    het_y = [];
    het_x = [];
    wt_y = [];
    wt_x = [];
    for i=1:10
        if freqs(p)==10 && i>5
            continue
        end
        vals = tblsum.(['mean_epsc' num2str(i,'%02d') '_amplitude_norm'])(ind_het & crit);
        het_y = [het_y; vals];
        het_x = [het_x; i*ones(size(vals))];

        vals = tblsum.(['mean_epsc' num2str(i,'%02d') '_amplitude_norm'])(ind_wt & crit);
        wt_y = [wt_y; vals];
        wt_x = [wt_x; i*ones(size(vals))];
    end
    ivt_graph({het_y,wt_y},{het_x,wt_x},'style','xy','errorbars','sem',...
        'errorbars_sides','both',...
        'axishandle',h(p+3),'showpoints',2,...
        'color',{params.color_het,params.color_wt});
    ylabel('EPSC amplitude (norm)')
    title([num2str(freqs(p)) ' Hz'])
    ylim([0 1.2]);
    hold off
end % panel p

%%
figure
yhet = tblsum.mean_epsc01_amplitude_pA(crit & ind_het);
ywt = tblsum.mean_epsc01_amplitude_pA(crit & ind_wt);
ivt_graph({-yhet,-ywt},[],'style','bar','errorbars','sem',...
    'color',{[0.5 0.5 1],[0.8 0.8 0.8]},'spaced',3,...
    'xticklabels',{'Stxbp1 +/-','Wild Type'},'showpoints',0,...
    'rotate_xticklabels',45)
ylabel('First EPSC amplitude (pA)')
smaller_font(-5);

%% Scatter between amplitudes
cellnames = unique(tblsum.cellname);
n_cells = length(cellnames);
short_term_depression = NaN(4,n_cells);


for c = 1:n_cells
    tmp = tbl.short_term_depression(tbl.stimulation_amplitude_mA==80 & tbl.cellname==cellnames(c) & tbl.stimulation_frequency==25);
    if ~isempty(tmp)
        short_term_depression(1,c) = tmp;
    end
    tmp = tbl.short_term_depression(tbl.stimulation_amplitude_mA==80 & tbl.cellname==cellnames(c) & tbl.stimulation_frequency==40);
    if ~isempty(tmp)
        short_term_depression(2,c) = tmp;
    end
end
figure;
scatter(short_term_depression(1,:),short_term_depression(2,:))
xlim([-0.5 1])
ylim([-0.5 1])
axis square
xyline;
corrcoef(short_term_depression(1,:),short_term_depression(2,:),'rows','complete')
xlabel('STD @ 25 Hz, 80 mA')
ylabel('STD @ 40 Hz, 80 mA')



