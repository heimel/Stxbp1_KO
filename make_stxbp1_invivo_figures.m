% make_stxbp1_invivo_figures
%
% Run first section first, before running individual sections
%
% To run with copy of data in repository, add this folder to the path and
% add to processparams_local.m in MATlAB path:
% params.databasepath_localroot = fileparts(which('make_stxbp1_invivo_figures'));
%
% or make Stxbp1_KO\Databases the working directory.
%
% To run with original data, add to processparams_local.m in MATlAB path:
% params.databasepath_localroot = '\\vs04.herseninstituut.knaw.nl\VS04-CSF-3\Cazemier\Stxbp1_KO\Data_collection\20.20.02';
%
% To reproduce the figures from the raw data, analyses all records with
% analyse_testrecord and next run perform_post_analysis_invivo.
%
% 2021-2026, Alexander Heimel
%

params = ax_default_parameters(); %#ok<*UNRCH>

savefigs = false;
experiment('20.20.02');
host('nin380');

mousedb = load_mousedb;
WT = 1;
HET = 2;

genotypes = {'WT','HET'};

clr{WT} = [0 0 0];
clr{HET} = [1 0 0];

faceclr{WT} = 0.7*[1 1 1];
faceclr{HET} = [1 0 0 ];

mice{WT} = mousedb(find_record(mousedb,'mouse=20.20*,(typing_koki=0|typing_cre=0)'));
mice{HET} = mousedb(find_record(mousedb,'mouse=20.20*,typing_koki=1,typing_cre=1'));

filename = 'ec.mat';
[db,filename] = load_testdb(filename);

set(groot,'DefaultFigureWindowStyle','normal');
set(groot, 'defaultAxesTickDir', 'out');
set(groot,  'defaultAxesTickDirMode', 'manual');
set(groot,  'defaultAxesFontSize', 20);

limit_sg = 'roc_auc,[0.95 1],snr,[5,inf]'; % the roc criterium makes sure there is a response to pathc
crit_sg = 'roc_auc>0.95,snr>5';
limit_ps = 'response_max{1},[2 inf],zetap,[0 0.05],snr,[5 inf]';
crit_ps = 'response_max{1}>2,zetap<0.05,snr>5';
limit_dir = 'response_max{1},[2 inf],snr,[5 inf],orientation_selectivity_index{1},[-inf inf]';
return

%% Make example adaptation figure
% [db,filename] = load_testdb(filename);
% [db,filename] = load_testdb('ec');
record = db(find_record(db,'mouse=20.20.02.10,test=t-8'));
measure = record.measures(find_record(record.measures,'index=83'));
figure
hold on
fill([measure.psth_tbins_all{1} 3],[measure.psth_count_all{1} 0]*100,'-k')
ylabel('Rate (Hz)');
xlabel('Time (s)');
axis square

%% Find typical psth
%experiment('20.20.02');
%host('nin380');
%[db,filename] = load_testdb('ec');
[db,filename] = load_testdb(filename);
db_sg = db(find_record(db,'stim_type=sg,reliable!0,comment!*off*'));
limit = 'time_onset,[0.01 0.1],rate_peak,[2 inf],snr,[7 inf],roc_auc,[0.85 1]';
crit = 'time_onset>0.01,time_onset<0.05,rate_peak>1,snr>7,roc_auc>0.95';
mdb = load_mousedb();
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');
figure
for m = indmice{WT}
    ind = find_record(db_sg,['mouse=' mdb(m).mouse]);
    for i = ind
        measures = db_sg(i).measures;
        measures = measures(find_record(measures,crit));
        for j = 1:length(measures)
            logmsg(['mouse=' db_sg(i).mouse ',test=' db_sg(i).test ',index=' num2str(measures(j).index)]);
            plot(measures(j).psth.tbins,measures(j).psth.data,'-');
            % pause
        end
    end
end
%% Figure 1a Effect of STDP on gain control
db = load_testdb(filename);
x = linspace(0,100,1000);
r = x;
rs = x./(1+0.008*x);
figure
plot(x,r);
hold on
plot(x,rs);
legend('No short-term depression','With short-term depression','location','NorthOutside');
legend boxoff
ylabel('Postsynaptic resp. (sp/s)');
xlabel('Presynaptic rate (sp/s)');
box off
ylim([0 120])
set(gca,'Position',[0.3 0.2 0.3 0.5]);
if savefigs
    exportgraphics(gca,'nfig1a.pdf'); %#ok<*UNRCH>
end
%% Figure 1b Effect of STDP on XOS
make_explanation_figure_stdp_xos
%% Figure 3b Make stochastic grid stimulus
M = 128*ones(5,7,3,'uint8');
M(3,2,:)=255;
image(M)
axis image off
if savefigs
    imwrite(M,'sg_stim.png')
end
%% Figure 3d RF on size
gdb = load_graphdb();
groupdb = load_groupdb();
rec = gdb(find_record(gdb,'name=20.20.02 RF onsize'));
rec.limit = limit_sg;
rec.extra_options = 'nocomment,off,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both,spacepoints_y2x,25';
compute_graphrecord(rec,db,[],groupdb);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig3d.pdf');
end

%% Figure 3e bottom WT
% experiment('20.20.02');
% host('nin380');
% db = load_testdb('ec');
figure('windowstyle','normal');
record = db(find_record(db,'mouse=20.20.02.13,test=t-8'));
measure = record.measures(find_record(record.measures,'index=13'));
axes('position',[0.2 0.2 0.6 0.4]);
hold on
box off
plot(measure.psth.tbins,measure.psth.data,'k-');
xlim([-0.3 0.41]);
xlabel('Time from stimulus onset (s)');
ylabel('Rate (sp/s)');
if savefigs
    exportgraphics(gca,'nfig3etop.pdf');
end

%% Figure 3e bottom HET
% experiment('20.20.02');
% host('nin380');
% [db,filename] = load_testdb('ec');
figure('windowstyle','normal');
record = db(find_record(db,'mouse=20.20.02.11,test=t-7'));
measure = record.measures(find_record(record.measures,'index=21'));
axes('position',[0.2 0.2 0.6 0.4]);
hold on
box off
plot(measure.psth.tbins,measure.psth.data,'r-');
xlim([-0.3 0.41]);
xlabel('Time from stimulus onset (s)');
ylabel('Rate (sp/s)');
if savefigs
    exportgraphics(gca,'nfig3ebot.pdf');
end

%% Figure 3f Psth SG
mdb = load_mousedb;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');
%[db,filename] = load_testdb('ec');
db_sg = db(find_record(db,'stim_type=sg,reliable!0,comment!*off*'));
crit = crit_sg;
figure
hold on
count = 0;
hl = cell(2,1);
h = cell(2,1);
for t = [WT HET]
    tbins = [];
    data = [];
    hl{t} = [];
    for m = indmice{t}
        ind_m = find_record(db_sg,['mouse=' mdb(m).mouse]);
        mdb(m).mouse
        for i=1:length(ind_m)
            measures = db_sg(ind_m(i)).measures;
            measures = measures(find_record(measures,crit));
            for ms = 1:length(measures)
                measure = measures(ms);
                hl{t}(end+1) = measure.response_halflife;
                [mr,ind] = max(measure.psth.data);
                halfresponse=find(measure.psth.data(ind:end)<((mr-measure.rate_spont)/2+measure.rate_spont),1)*0.01;
                hl{t}(end) = halfresponse;
                tm = measure.psth.tbins(ind);
                tbins = [tbins measure.psth.tbins ]; 
                data = [data (measure.psth.data)/(mr) ]; 
                count = count + 1;
            end % ms
        end % i
    end % m
    [tbins, ind] = sort(tbins);
    data = data(ind);
    x = slidingwindowfunc(tbins,tbins,-0.4,0.01,0.4,0.03,'mean');
    y = slidingwindowfunc(tbins,data,-0.4,0.01,0.4,0.03,'mean');
    dy = slidingwindowfunc(tbins,data,-0.4,0.01,0.4,0.03,'sem');
    cx = [x fliplr(x)];
    cy = [y+dy fliplr(y-dy)];
    hh = patch(cx,cy,clr{t},'FaceColor',clr{t},'FaceAlpha',0.3,'LineStyle','none');
    h{t} = plot(x,y,'Color',clr{t});
end % t
box off
xlim([-0.05 0.35]);
ylim([0 1]);
xlabel('Time from patch onset (s)');
ylabel('Normalized rate');
legend([h{WT} h{HET}],'WT','HET')
legend boxoff
set(gca,'ytick',0:0.2:1);
disp(['#cells = ' num2str(count)]);
set(gca,'Position',[0.3 0.2 0.5 0.7]);
if savefigs
    exportgraphics(gca,'nfig3f.pdf');
end

%% Figure 3g Response peak log
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Response peak log'));
set(groot,'DefaultFigureWindowStyle','normal');
rec.limit = limit_sg;
rec.extra_options = 'nocomment,off,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both,spacepoints_y2x,0.85';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
set(gca,'ytick',log10([1 2 3 4 5 6 7 8 9 10 20 30 40 50 60 70 80 90 100]));
set(gca,'yticklabel',{'1',[],[],[],'5' ,[],[],[],[],'10' ,[],[],[],'50',[],[],[],[],'100'});
ylim([0 log10(50)])
if savefigs
    exportgraphics(gca,'nfig3g.pdf');
end
disp(['mean: ' mat2str(10.^cellfun(@mean,values_y),3) ' Hz']);
disp(['s.e.m.: ' mat2str(10.^cellfun(@sem,values_y),3) ' Hz']);

%% Figure 3h Half life per unit
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 response halflife per unit'));
set(groot,'DefaultFigureWindowStyle','normal');
rec.extra_options = 'nocomment,off,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both,jitter_y,0.01,spacepoints_y2x,0.175';
rec.limit = limit_sg;
rec.test = 'ttest2';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig3h.pdf');
end

%% Figure 4 Contrast tuning
%% Figure 4a Explanation contrast tuning
% experiment('20.20.02');
% host('nin380');
% db = load_testdb('ec');
mouse = '20.20.02.14,test=t-7';
index = 93;
record = db(find_record(db,['mouse=' mouse]));
ind = [record.measures.index]==index;
measures = record.measures(ind);

figure
hold on
errorbar( measures.range{1}*100,measures.rate{1},measures.curve{1}(4,:),'ko','markersize',6,'markerfacecolor',[0 0 0]);
yl = ylim;
ylim([0 yl(2)]);
xlim([ 0 100]);
plot(xlim,measures.rate_spont{1}*[ 1 1],'k--');
xlabel('Contrast (%)');
ylabel('Rate (sp/s)');
xf = linspace(0,1,1000);
yf = measures.nk_rm{1}*xf.^measures.nk_n{1}./(measures.nk_b{1}^measures.nk_n{1} +xf.^measures.nk_n{1});
plot(100*xf,yf+measures.rate_spont{1},'k-');
ind = find(xf>measures.c50{1},1);
plot(100*measures.c50{1}*[1 1],measures.rate_spont{1} + [0  yf(ind)] ,'m');
plot(100*[measures.c50{1} 1],measures.rate_spont{1} + [yf(ind) yf(ind)] ,'--m');

cXX = @(f,b,n) ((f * b^n)/(b^n+1-f))^(1/n);
c25 = cXX(0.25,measures.nk_b{1},measures.nk_n{1});
c50 = cXX(0.50,measures.nk_b{1},measures.nk_n{1});
c75 = cXX(0.75,measures.nk_b{1},measures.nk_n{1});
ind25 = find(xf>c25,1);
ind50 = find(xf>c50,1);
ind75 = find(xf>c75,1);
plot(100*[xf(ind25) xf(ind25)],[0 yf(ind25)]+measures.rate_spont{1},'color',[0 0.5 0]);
plot(100*[xf(ind25) 1],[yf(ind25) yf(ind25)]+measures.rate_spont{1},'--','color',[0 0.5 0]);

plot(100*[xf(ind75) xf(ind75)],[0 yf(ind75)]+measures.rate_spont{1},'color',[0 0.5 0]);
plot(100*[xf(ind75) 1],[yf(ind75) yf(ind75)]+measures.rate_spont{1},'--','color',[0 0.5 0]);

plot(100*xf(ind25:ind75),yf(ind25:ind75)+measures.rate_spont{1},'color',[0 0.5 0]);
ps = polyshape( 100*[xf(ind25) xf(ind75) xf(ind75) xf(ind25) xf(ind25)],[5.5 5.5 5.7 5.7 5.5]);
plot(ps,'FaceColor',[0 0.5 0],'FaceAlpha',0.5,'LineSTyle','none');

yyaxis right
ylim([-measures.rate_spont{1}/(max(yf))  1 + (6-max(yf)-measures.rate_spont{1})/(max(yf))]);
ylabel('Normalized response');
set(gca,'ytick',0:0.25:1);
set(gca,'yticklabel',{'0','1/4','1/2','3/4','1'});
set(gca,'ycolor',[0 0 0 ]);

set(gca,'xtick',0:20:100);
set(gca,'xticklabel',{'0','20','40','60','80','100'});
set(gca,'XTickLabelRotation',0);
text(c50*100,1.1,'Dynamic range','color',[0 0.5 0],'horizontalalignment','center','fontsize',14);
text(c50*100,-0.15,'C50','color',[1 0 1],'horizontalalignment','center','fontsize',14);

set(gca,'Position',[0.3 0.2 0.5 0.7]);

if savefigs
    exportgraphics(gca,'nfig4a.pdf');
end

%% Find example for illustrating dynamic ranges
figure
for i = 1:length(db)
    record = db(i);
    mouse = mousedb(find_record(mousedb,['mouse=' record.mouse]));
    if mouse.typing_koki
        clr = params.color_het;
    else
        clr = params.color_wt;
    end
    if contains(record.comment,'lower')
        continue
    end
    if isempty(record.measures) || ~isfield(record.measures,'variable') || ~strcmp(record.measures(1).variable,'contrast')
        continue
    end
    for j = 1:length(record.measures)
        measures = record.measures(j);
        if measures.response_max{1}<2 || ~isfield(measures,'zetap') ||  measures.zetap>0.05 || measures.snr<5 || measures.rate_spont{1}>3
            continue
        end

        % low DR examples
        if measures.dynamic_range{1}>0.28 || measures.dynamic_range{1}<0.20
            continue
        end

        % high DR examples
        % if measures.dynamic_range{1}>0.45 || measures.dynamic_range{1}<0.35 
        %     continue
        % end

        % selected examples
        % include = false;
        % if (i==3 && j==35) || (i==157 && j==26) || (i==104 && j==27) || (i==142 && j==24)
        %     include = true;
        % end
        % if ~include
        %     continue
        % end
       
        first_response = (measures.curve{1}(2,1) - measures.rate_spont{1}) / (measures.curve{1}(2,end) - measures.rate_spont{1});
        if first_response>0.25
            continue
        end
        nexttile();
        plot_contrast_tuning(db,i,j,mousedb,params);
        title(['i=' num2str(i) ',j=' num2str(j) ',KO=' num2str(mouse.typing_koki)],...
            'fontweight','normal','fontsize',8)
    end % j
end % i

%% New Figure 4B

figure()

h = 1.4;
w = 2.0;
l = 2;
b = 1;
d = 0.6;

% if (i==3 && j==35) || (i==157 && j==26) || (i==104 && j==27) || (i==142 && j==24)
axes('Units','centimeters','Position',[l b+h+d w h],'FontSize',8);
plot_contrast_tuning(db,3,35,mousedb,params);
xlabel('');

axes('Units','centimeters','Position',[l b w h],'FontSize',8);
plot_contrast_tuning(db,157,26,mousedb,params);

axes('Units','centimeters','Position',[l+w+d b+h+d w h],'FontSize',8);
plot_contrast_tuning(db,142,24,mousedb,params);
xlabel('');
ylabel('');

axes('Units','centimeters','Position',[l+w+d b w h],'FontSize',8);
plot_contrast_tuning(db,104,27,mousedb,params);
ylabel('');
if savefigs
    exportgraphics(gcf,'fig4b.pdf');
end

%% Figure 4b Mean contrast tuning
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Mean contrast tuning'));
rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'xtick',0:20:100);
set(gca,'XTickLabelRotation',0);
set(gca,'ytick',0:0.2:1);
ylim([0 1]);
c = get(gca,'children');
legend([c(4) c(3)],'WT','HET','location','best');
legend boxoff
set(gca,'Position',[0.3 0.2 0.3 0.5]);

if savefigs
    exportgraphics(gca,'nfig4b.pdf');
end
%% Figure 4c C50
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 c50 per unit'));
rec.limit = limit_ps;
set(groot,'DefaultFigureWindowStyle','normal');
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig4c.pdf');
end
%% Figure 4d Dynamic range
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Dynamic range per unit'));
rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig4d.pdf');
end

%% Figure 5 XOS
%% Figure 5a Stimulus

figure
[X,Y] = meshgrid(1:300,1:300);
im1 = 128 + 32*sign(sin( 0.05*(X + Y)));

axes('position',[0.2 0.7 0.25 0.25])
image(im1)
axis image off
colormap gray
if savefigs
    exportgraphics(gca,'nfig5a1.pdf');
end
im2 = 128 + 32*sign(sin( 0.05*(X - Y)));
axes('position',[0.2 0.4 0.25 0.25])
image(im2)
axis image off
colormap gray
if savefigs
    exportgraphics(gca,'nfig5a2.pdf');
end

axes('position',[0.2 0.1 0.25 0.25])
image(im2+im1-128)
axis image off
colormap gray
if savefigs
    exportgraphics(gca,'normaization_fig5a3.pdf');
end

%% Figure 5b1 Example xos strong suppression figure
%[db,filename] = load_testdb('ec');
%record = db(find_record(db,'mouse=20.20.02.10,test=t-12'));
%measure = record.measures(find_record(record.measures,'index=113'));
record = db(find_record(db,'mouse=20.20.02.06,date=2021-01-19,test=t-5'));
measure = record.measures(find_record(record.measures,'index=12'));
figure;
axes('position',[0.2 0.3 0.3 0.5]);
hold on
bar(measure.rate{1}([3 2 4]),'facecolor',0.7*[1 1 1]);
errorbar(measure.curve(2,[3 2 4]),measure.curve(4,[3 2 4]),'k','linestyle','none')
xlim([0.5 3.5])
plot(xlim,measure.rate{1}(1)*[1 1],'--k')
set(gca,'xtick',1:3)
set(gca,'xticklabel',{'Optimal','Cross','Plaid'})
set(gca,'XtickLabelRotation',60);
ylabel('Rate (sp/s)')
title(['MI = ' num2str((measure.xos_linearity{1}-1)/(measure.xos_linearity{1}+1),1) ...
    '\newlineXOSI = ' num2str(measure.xos_index{1},1)] ,'FontWeight','Normal','FontSize',14);
if savefigs
    exportgraphics(gca,'nfig5b1.pdf');
end
%% Figure 5b2 Example xos strong superlinear figure
record = db(find_record(db,'mouse=20.20.02.13,date=2021-06-02,test=t-14'));
measure = record.measures(find_record(record.measures,'index=11'));
figure;
axes('position',[0.2 0.3 0.3 0.5]);
hold on
bar(measure.rate{1}([2 3 4]),'facecolor',0.7*[1 1 1]);
errorbar(measure.curve(2,[ 2 3 4]),measure.curve(4,[ 2 3 4]),'k','linestyle','none')
xlim([0.5 3.5])
plot(xlim,measure.rate{1}(1)*[1 1],'--k')
set(gca,'xtick',1:3)
set(gca,'xticklabel',{'Optimal','Cross','Plaid'})
set(gca,'XtickLabelRotation',60);
ylabel('Rate (sp/s)')

title(['MI = ' num2str((measure.xos_linearity{1}-1)/(measure.xos_linearity{1}+1),1) ...
    '\newlineXOSI = ' num2str(measure.xos_index{1},2)] ,'FontWeight','Normal','FontSize',14);
if savefigs
    exportgraphics(gca,'nfig5b2.pdf');
end
%% Calculation for Figure 5C-D
logmsg('Note that the limiting criteria have to be set explicitly here');
mdb = load_mousedb;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');

[db,filename] = load_testdb('ec');
db_cross = db(find_record(db,'reliable!0,comment=*ross*,stim_type=stimnumber'));
crit  = crit_ps;
r = cell(2,1);
r_normalized = cell(2,1);
for t = [WT HET]
    tbins = [];
    data = [];
    hl{t} = [];
    r{t} = [];
    count = 1;
    for m = indmice{t}
        ind_m = find_record(db_cross,['mouse=' mdb(m).mouse]);
        for i=1:length(ind_m)
            measures = db_cross(ind_m(i)).measures;
            measures = measures(find_record(measures,'snr>5'));
            for ms = 1:length(measures)
                measure = measures(ms);
                if measure.response_max{1}>2 && measure.zetap<0.05
                    r{t}(count,:) = measure.response{1};

                    if r{t}(count,3)>r{t}(count,2)
                        temp = r{t}(count,2);
                        r{t}(count,2) = r{t}(count,3);
                        r{t}(count,3) = temp;
                    end
                    count = count + 1;
                end
            end % ms
        end % i
    end % m
    r_normalized{t} = r{t}./repmat(r{t}(:,2),1,4);
end % t
logmsg('Finished calculation.')
%% Figure 5c Population response
ivt_graph({...
    r_normalized{1}(:,3),r_normalized{2}(:,3),...
    r_normalized{1}(:,4),r_normalized{2}(:,4)},[1 2 4 5],...
    'style','level',...
    'color',{faceclr{WT},faceclr{HET}},...
    'spaced',3,'signif_y',[3 NaN;4 NaN;7 NaN;8 NaN],...
    'test','ttest2','markersize',4,'barwidth',0.3,...
    'points_shiftx',-0.2,'errorbars','sem','errorbars_sides','both')
ylabel('Normalized response');
set(gca,'xaxislocation','origin');
set(gca,'xtick',[]);
set(gca,'Position',[0.3 0.2 0.4 0.5]);
plot(xlim,[1 1],'k--');
text(1,-0.8,'WT','HorizontalAlignment','Center','FontSize',14);
text(2,-0.8,'HET','HorizontalAlignment','Center','FontSize',14);
text(4,-0.8,'WT','HorizontalAlignment','Center','FontSize',14);
text(5,-0.8,'HET','HorizontalAlignment','Center','FontSize',14);
text(1.5,3.2,'Cross','HorizontalAlignment','Center','FontSize',14);
text(4.5,3.2,'Plaid','HorizontalAlignment','Center','FontSize',14);
if savefigs
    exportgraphics(gca,'nfig5c.pdf');
end
[~,p,~,stats] = ttest2(r_normalized{1}(:,3),r_normalized{2}(:,3));
disp(['Cross, ttest2, p = ' num2str(p,3) , ', t[' num2str(stats.df) '] = ' num2str(stats.tstat,3)  ])
[~,p,~,stats] = ttest2(r_normalized{1}(:,4),r_normalized{2}(:,4));
disp(['Plaid, ttest2, p = ' num2str(p,3) , ', t[' num2str(stats.df) '] = ' num2str(stats.tstat,3)  ])

%% Figure 5d Scatter responses
set(groot,'DefaultFigureWindowStyle','normal');
figure;
hold on
plot([-0.5 1.1],1+[-0.5 1.1],'k'); % linear addition
set(gca,'clipping','off');
plot([-0.5 1.1],[1 1],'k'); % XOS
h = gobjects(2,1);
for t=1:2
    h(t) = plot( r_normalized{t}(:,3), r_normalized{t}(:,4),'ok',...
        'MarkerSize',5,'MarkerFaceColor',faceclr{t});
end
xlim([-0.5 1]);
ylim([0 3]);
ylabel('Plaid response (norm.)');
xlabel('Cross response (norm.)');
fs = 14;
text(1.1,0.5,'Cross-orientation\newlinesuppression','verticalalignment','middle','FontSize',fs,'FontAngle','italic');
text(1.1,1.5,'Sublinear\newlineaddition','verticalalignment','middle','FontSize',fs,'FontAngle','italic');
text(0.8,3.4,'Superlinear\newlineaddition','verticalalignment','middle','FontSize',fs,'FontAngle','italic');
text(1.1,1.0,'XOSI = 0','verticalalignment','middle','FontSize',fs);
text(1.1,2.1,'Masking = 0','verticalalignment','middle','rotation',45,'FontSize',fs);
legend(h,'WT','HET','Location','NorthOutside');
set(gca,'position',[0.2 0.2 0.22 0.6]);
if savefigs
    exportgraphics(gca,'nfig5d.pdf');
end

%% Figure 5e XOSI
set(groot,'DefaultFigureWindowStyle','normal');

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 xos index per unit'));
rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
xlabel('');
text(1.5,-2.6,'Stxbp1^{Vglut2}','HorizontalAlignment','Center','FontSize',14);
if savefigs
    exportgraphics(gca,'nfig5e.pdf');
end

%% Figure 5f MI
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 xos linearity per unit'));
rec.limit = limit_ps;
rec.measures = '1/(1+1/ec:xos_linearity{1})- 1/(ec:xos_linearity{1}+1)';
rec.measurelabels = 'Masking Index (MI)';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig5f.pdf');
end

%% Figure 6atop example direction selective neuron WT
% experiment('20.20.02');
% host('nin380');
% db = load_testdb('ec');
record = db(find_record(db,'mouse=20.20.02.01,date=2020-11-30,test=t-7'));
m = record.measures;
measures = m(find_record(m,'index=82'));
figure
axes('position',[0.2 0.2 0.6 0.4]);
hold on
errorbar([measures.curve{1}(1,:) 360],...
    [measures.curve{1}(2,:) measures.curve{1}(2,1)],...
    [measures.curve{1}(4,:) measures.curve{1}(4,1)],'.k')
plot([measures.curve{1}(1,:) 360],[measures.curve{1}(2,:) measures.curve{1}(2,1)],'.k')
plot(xlim,measures.rate_spont{1}*[1 1] ,'--k');
set(gca,'xtick',0:90:360);
set(gca,'xticklabel',{'0','','180','','360'});
set(gca,'Xticklabelrotation',0)
xlabel('Direction (deg)');
ylabel('Rate (spikes/s)');
text(320,5,['DSI = ' num2str(measures.direction_selectivity_index{1},2)],'fontsize',12);
x = measures.curve{1}(1,:);
y = measures.curve{1}(2,:);
par = fit_direction_tuning(x,y,false);
xf = 0:360;
plot(xf,direction_tuning_dg(par,xf),'-k');
if savefigs
    exportgraphics(gca,'fig6atop.pdf');
end
%% Figure 6abot example direction selective neuron HET
% experiment('20.20.02');
% host('nin380');
% db = load_testdb('ec');
record = db(find_record(db,'mouse=20.20.02.10,date=2021-02-17,test=t-11'));
m = record.measures;
measures = m(find_record(m,'index=12'));
figure('windowstyle','normal');
axes('position',[0.2 0.2 0.6 0.4]);
hold on
errorbar([measures.curve{1}(1,:) 360],...
    [measures.curve{1}(2,:) measures.curve{1}(2,1)],...
    [measures.curve{1}(4,:) measures.curve{1}(4,1)],'.k')
plot([measures.curve{1}(1,:) 360],[measures.curve{1}(2,:) measures.curve{1}(2,1)],'.k')
plot(xlim,measures.rate_spont{1}*[1 1] ,'--r');
set(gca,'xtick',0:90:360);
set(gca,'xticklabel',{'0','','180','','360'});
xlabel('Direction (deg)');
ylabel('Rate (spikes/s)');
text(320,16,['DSI = ' num2str(measures.direction_selectivity_index{1},2)],'fontsize',12);
x = measures.curve{1}(1,:);
y = measures.curve{1}(2,:);
par = fit_direction_tuning(x,y,false);
xf = 0:360;
plot(xf,direction_tuning_dg(par,xf),'-r');
ylim([5 20])
if savefigs
    exportgraphics(gca,'fig6abot.pdf');
end
%% Figure 6b Population tuning

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Population tuning'));
rec.limit = limit_ps;
rec.measures = 'ec:range{1},ec:response_normalized{1}';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.3 0.5]);
xlabel('Relative direction (deg)','FontName','Arial');
xlim([-180 180]);
legend('WT','HET','location','best');
legend box off
if savefigs
    exportgraphics(gca,'fig6b.pdf');
end

%% Figure 6c DSI per unit
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 DSI per unit'));
%limit_dir = rec.limit;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig6c.pdf');v
end

%% Figure 6d Direction selective neurons
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Direction selective neurons'));
rec.limit = limit_dir;
rec.signif_y = [2 20];
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.15 0.4]);
M = [ sum(values_y{1}==0) sum(values_y{1}==100);...
    sum(values_y{2}==0) sum(values_y{2}==100)];
p = chi2class(M);
disp(['Chi-square test p = ' num2str(p,3)]);
if savefigs
    exportgraphics(gca,'fig6d.pdf');
end

%% Figure 6e OSI per unit all units
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI per unit'));
rec.limit = limit_dir;

compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);

if savefigs
    exportgraphics(gca,'fig6e.pdf');
end

%% Figure 6f OSI per unit all units no direction selective
set(groot,'DefaultFigureWindowStyle','normal');

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI per unit'));
rec.limit = [limit_dir ',direction_selectivity_index{1},[-inf,0.33]'];
rec.signif_y = [2 0.9];
compute_graphrecord(rec);
title('Without\newlinedirection neurons','Fontweight','normal','FontSize',12);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig6f.pdf');
end

%% Figure 6g Orientation Selectivity Regress out direction selectivity
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI vs DSI'));
rec.measures = 'ec:direction_selectivity_index{1},ec:orientation_selectivity_index{1}';
rec.limit = limit_dir;
compute_graphrecord(rec);
dsi = cell(2,1);
osi = cell(2,1);
for t = 1:2
    dsi{t} = values_x{t};
    osi{t} = values_y{t};
end

d = [dsi{:}];
o = [osi{:}];
pf = polyfit(d,o,1);
figure
ivt_graph({osi{1}-pf(1)*dsi{1},osi{2}-pf(1)*dsi{2}},[],...
    'style','level','errorbars','sem','showpoints',1,'spaced',3,...
    'markersize',4,'barwidth',0.3,'points_shiftx',-0.2,'errorbars_sides','both',...
    'color',{faceclr{WT},faceclr{HET}},'test','ttest2' );
ylabel('OSI with DSI regressed out');
xlabel('Stxbp1^{Vglut2}');
set(gca,'xtick',[1 2]);
set(gca,'xticklabel',{'WT','HET'});
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig6g.pdf');
end

%% Figure 6h Orientation selective neurons
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Orientation selective neurons'));
rec.limit = [limit_dir ',direction_selectivity_index{1},[-inf,0.33]'];
compute_graphrecord(rec);
ylim([0 50]);
title('Without\newlinedirection neurons','Fontweight','normal','FontSize',12);
set(gca,'Position',[0.3 0.2 0.15 0.4]);
M = [ sum(values_y{1}==0) sum(values_y{1}==100);...
    sum(values_y{2}==0) sum(values_y{2}==100)];
p = chi2class(M);
disp(['Chi-square test p = ' num2str(p,3)]);
if savefigs
    exportgraphics(gca,'fig6h.pdf');
end

%% Figure 6i F1/F0 per unit all units
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Dir F1/F0 per unit'));
rec.limit = limit_dir;
rec.style = 'level';
rec.extra_options = 'variable,angle,comment,dir tuning,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both';
rec.test = 'ttest2';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig6i.pdf');
end


%% Analyze development of orientation selectivity for Reviewer Figure 1

% reanalyze with  params.post_window = [0 0.1] for first 100 ms
% and with params.post_window = [0.2 inf] for selectivity after 200 ms 
% make these temporary setting changes in processparams_local.m

mdb = load_mousedb;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');
[db,filename] = load_testdb('ec');
db_dirtuning = db(find_record(db,'reliable!0,comment=*dir tuning*'));
for i = 1:length(db_dirtuning)
    disp(['Analyzing record ' num2str(i) ' of '  num2str(length(db_dirtuning))]);
    record = analyse_ectestrecord(db_dirtuning(i),false,false)
    db_dirtuning(i) = record;
end
params = ecprocessparams();
if all(params.post_window == [0 0.1])
     save('Databases\db_early.mat','db_dirtuning'); % already done
elseif all(params.post_window == [0.1 0.2]) 
     save('Databases\db_middle.mat','db_dirtuning'); % already done.
elseif all(params.post_window == [0.2 0.3])  
     save('Databases\db_late.mat','db_dirtuning'); % STILL TO DO
elseif all(params.post_window == [0 0.03]) 
     save('Databases\db_too_early.mat','db_dirtuning');
elseif all(params.post_window == [0.3 Inf]) 
     save('Databases\db_very_late.mat','db_dirtuning');
else
    logmsg('Unknown post_window')
     save('Databases\db_unknown_selectivity.mat','db_dirtuning');
end


%% Reviewer Figure 1 about orientation index in early time windows
db_full = db;

load('Databases\db_early.mat','db_dirtuning');
db_early = db_dirtuning;

load('Databases\db_middle.mat','db_dirtuning');
db_middle = db_dirtuning;

load('Databases\db_too_early.mat','db_dirtuning');
db_too_early = db_dirtuning;

load('Databases\db_late.mat','db_dirtuning');
db_late = db_dirtuning;

load('Databases\db_very_late.mat','db_dirtuning');
db_very_late = db_dirtuning;

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI per unit'));
rec.limit = limit_dir;
rec.measures = 'ec:orientation_selectivity_index{1}';

logmsg('Loaded databases and graphrecord')

count = 1;
koki = [];
mousedb = load_mousedb;

orientation_selectivity_index = [];
mouse = {};
selected_units = zeros(0,2);
for i = 1:length(db_full)
    record = db_full(i);
    if record.reliable==0
        continue
    end
    mouse_record = mousedb(find_record(mousedb,['mouse=' record.mouse]));
    for m = 1:length(record.measures)
        measure = record.measures(m);
        if isempty(measure) || ~isfield(measure,'variable') || ~strcmp(measure.variable,'angle')
            continue
        end
        if isnan(measure.response_max{1}) || isnan(measure.snr) || measure.response_max{1}<2 || measure.snr<5 
            continue
        end
        if isempty(strfind(record.comment,'dir tuning'))
            continue
        end
        mouse{count} = record.mouse;
        selected_units(count,:) = [i m];
        koki(count) = mouse_record.typing_koki;
        orientation_selectivity_index(count) = measure.orientation_selectivity_index{1};
        count = count + 1;
    end
end

% Rows correspond to the preceding OSI selection, columns to time windows.
epoch_databases = {db_full,db_too_early,db_early,db_middle,db_late,db_very_late};
epoch_labels = {'Full','0-30 ms','0-100 ms','100-200 ms','200-300 ms','300-1000 ms'};
n_epochs = numel(epoch_databases);
orientation_index = nan(numel(orientation_selectivity_index),n_epochs);
plotted_units = isfinite(orientation_selectivity_index) & (koki==0 | koki==1);

for unit = find(plotted_units(:))'
    full_record = db_full(selected_units(unit,1));
    full_measure = full_record.measures(selected_units(unit,2));
    full_responses = full_measure.response{1}(:);
    if isempty(full_responses) || ~any(isfinite(full_responses))
        continue
    end
    [~,preferred] = max(full_responses,[],'omitnan');
    target_angles = full_measure.range{1}(preferred) + [0 180 -90 90];
    orientation_index(unit,1) = orientation_index_at_directions(full_measure,target_angles);

    for epoch = 2:n_epochs
        epoch_db = epoch_databases{epoch};
        record_match = strcmp({epoch_db.mouse},full_record.mouse) & ...
            strcmp({epoch_db.date},full_record.date) & strcmp({epoch_db.test},full_record.test);
        if nnz(record_match) ~= 1
            continue
        end
        measures = epoch_db(record_match).measures;
        unit_match = arrayfun(@(m) isequal(m.index,full_measure.index) && ...
            strcmp(m.variable,'angle'),measures);
        if nnz(unit_match) == 1
            orientation_index(unit,epoch) = ...
                orientation_index_at_directions(measures(unit_match),target_angles);

            if orientation_index(unit,epoch)<-3 && ~isnan(orientation_index(unit,epoch))
                orientation_index(unit,epoch) = -3;
            end
            if orientation_index(unit,epoch)>3 && ~isnan(orientation_index(unit,epoch))
                orientation_index(unit,epoch) = 3;
            end
        end
    end
end

% Retain the same index cutoff used in the full-period plot.
group_values = cell(1,2*n_epochs);
for epoch = 1:n_epochs
    values = orientation_index(:,epoch);
    valid_index = isfinite(values) & values<=1;
    group_values{2*epoch-1} = values(valid_index & koki(:)==0);
    group_values{2*epoch} = values(valid_index & koki(:)==1);
end

group_x = reshape([1; 2] + 3*(0:n_epochs-1),1,[]);
h = ivt_graph(group_values,group_x,...
    'style','bar','spaced',3,'showpoints',0,...
    'signif_y',[2;28;54],'test','none',...
    'markersize',4,'barwidth',0.8,'points_shiftx','-0.2',...
    'errorbars_sides','both','color',repmat({faceclr{WT},faceclr{HET}},1,n_epochs),...
    'spacepoints_dmin','0.03','spacepoints_y2x','0.5');
set(gca,'XTick',1.5+3*(0:n_epochs-1),'XTickLabel',epoch_labels);
xlabel('Response window');
ylabel('Orientation index');
set(gca,'YGrid','off');
ylim([-0.1 0.8])
xlim([0 18])
fig = gcf;
fig.Units = 'centimeters';
fig.Position(3:4) = [18 10];
for i = 1:6
    [~,p]=ttest2(group_values{ 1+2*(i-1)},group_values{ 2+2*(i-1)})
    plot_significance(1.2+(i-1)*3,2.2+(i-1)*3,0.6,p)
end
legend([h.bar{1},h.bar{2}],{'WT','HET'},'location','northeastoutside')
legend boxoff 

if savefigs
    exportgraphics(gca,'revfig1.pdf'); %#ok<*UNRCH>
end

% Repeated-measures ANOVA of the orientation index for Reviewer Figure 1
% Use the same eligible neurons in all four windows, then average within mouse.
anova_values = orientation_index(:,3:6);
anova_windows = {'Early','Middle','Late','VeryLate'};
complete_units = all(isfinite(anova_values) & anova_values<=1,2) & ...
    (koki(:)==0 | koki(:)==1);
[anova_mice,~,mouse_group] = unique(mouse(complete_units));
anova_values = anova_values(complete_units,:);
unit_genotype = koki(complete_units);

mouse_values = nan(numel(anova_mice),numel(anova_windows));
mouse_genotype = nan(numel(anova_mice),1);
for mouse_index = 1:numel(anova_mice)
    mouse_units = mouse_group==mouse_index;
    mouse_values(mouse_index,:) = mean(anova_values(mouse_units,:),1);
    genotypes = unique(unit_genotype(mouse_units));
    assert(isscalar(genotypes),'Inconsistent genotype for mouse %s.',anova_mice{mouse_index});
    mouse_genotype(mouse_index) = genotypes;
end

n_wt = nnz(mouse_genotype==0);
n_het = nnz(mouse_genotype==1);
fprintf('Orientation-index ANOVA: %d WT mice (%d units), %d HET mice (%d units).\n', ...
    n_wt,nnz(unit_genotype==0),n_het,nnz(unit_genotype==1));

orientation_anova_data = array2table(mouse_values,'VariableNames',anova_windows);
orientation_anova_data.Mouse = anova_mice(:);
orientation_anova_data.Genotype = categorical(mouse_genotype,[0 1],{'WT','HET'});
within_design = table(categorical(anova_windows(:),anova_windows), ...
    'VariableNames',{'Window'});
orientation_rm = fitrm(orientation_anova_data,'Early-VeryLate ~ Genotype', ...
    'WithinDesign',within_design);
orientation_genotype_anova = anova(orientation_rm);
orientation_window_anova = ranova(orientation_rm,'WithinModel','Window');
disp(orientation_genotype_anova)
disp(orientation_window_anova)

%% Reanalyzing for reviewer figure 2
[db,filename] = load_testdb('ec');
db_cross = db(find_record(db,'reliable!0,comment=*ross*,stim_type=stimnumber'));
for i = 1:length(db_cross)
    disp(['Analyzing record ' num2str(i) ' of '  num2str(length(db_cross))]);
    record = analyse_ectestrecord(db_cross(i),false,false)
    db_cross(i) = record;
end
save('Databases\db_cross.mat','db_cross');

%% Reviewer Figure 2
load('Databases\db_cross.mat','db_cross');
db_f1f0 = db_cross;

[db,filename] = load_testdb('ec');
db_cross = db(find_record(db,'reliable!0,comment=*ross*,stim_type=stimnumber'));

% Use Figure 5E's WT/HET groups and apply its unit limits to the original data.
figure5e_options = {'limit',limit_ps};
xos_index = cell(2,1);
f1f0 = cell(2,1);
for i = 1:numel(db_cross)
    assert(strcmp(db_cross(i).mouse,db_f1f0(i).mouse) && ...
        strcmp(db_cross(i).date,db_f1f0(i).date) && ...
        strcmp(db_cross(i).test,db_f1f0(i).test), ...
        'The original and F1/F0 databases contain different records.');
    assert(numel(db_cross(i).measures)==numel(db_f1f0(i).measures), ...
        'The original and F1/F0 databases contain different numbers of units.');

    if any(strcmp(db_cross(i).mouse,{mice{WT}.mouse}))
        genotype = WT;
    elseif any(strcmp(db_cross(i).mouse,{mice{HET}.mouse}))
        genotype = HET;
    else
        continue
    end

    eligible_units = get_measure_from_record(db_cross(i),'index',[],figure5e_options);
    for j = 1:numel(db_cross(i).measures)
        measure_xos = db_cross(i).measures(j);
        measure_f1f0 = db_f1f0(i).measures(j);
        assert(measure_xos.index==measure_f1f0.index, ...
            'The original and F1/F0 databases contain units in a different order.');
        if ~ismember(measure_xos.index,eligible_units) || ...
                isempty(measure_xos.xos_index) || isempty(measure_xos.xos_index{1}) || ...
                isempty(measure_f1f0.f1f0) || isempty(measure_f1f0.f1f0{1})
            continue
        end
        xos_value = measure_xos.xos_index{1};
        f1f0_value = measure_f1f0.f1f0{1};
        if isscalar(xos_value) && isfinite(xos_value) && ...
                isscalar(f1f0_value) && isfinite(f1f0_value)
            xos_index{genotype}(end+1) = xos_value;
            f1f0{genotype}(end+1) = f1f0_value;
        end
    end
end

figure('WindowStyle','normal');
hold on
h = gobjects(2,1);
legend_labels = cell(2,1);
for genotype = [WT HET]
    h(genotype) = scatter(xos_index{genotype},f1f0{genotype},20, ...
        clr{genotype},'filled','MarkerFaceAlpha',0.5);

    [r,p] = corrcoef(xos_index{genotype},f1f0{genotype});
    legend_labels{genotype} = sprintf('%s (r = %.2f)',genotypes{genotype},r(2,1));
    logmsg([genotypes{genotype} ': Correlation coeffienct XOSI vs F1F0: ' num2str(r(2,1)) ', p = ' num2str(p(1,2))])
end
axis square
xlabel('XOSI');
ylabel('F1/F0');
legend(h([WT HET]),legend_labels([WT HET]),'Location','NorthEastOutside');
legend boxoff
box off
if savefigs
    exportgraphics(gca,'revfig2.pdf'); %#ok<*UNRCH>
end



 %% Helper functions

function index = orientation_index_at_directions(measure,target_angles) %#ok<*DEFNU>
index = nan;
angles = measure.range{1}(:);
responses = measure.response{1}(:) ;
if isempty(angles) || numel(angles) ~= numel(responses)
    return
end
angular_distance = abs(mod(angles - target_angles + 180,360) - 180);
[distance,direction_indices] = min(angular_distance,[],1);
if any(~isfinite(distance) | distance > 1e-6) || any(~isfinite(responses(direction_indices)))
    return
end
preferred_sum = sum(responses(direction_indices(1:2)));
orthogonal_sum = sum(responses(direction_indices(3:4)));
if preferred_sum ~= 0
    index = (preferred_sum - orthogonal_sum) / (preferred_sum);
end
end


function plot_contrast_tuning(db,i,j,mousedb,params) 

record = db(i);
measures = record.measures(j);

mouse = mousedb(find_record(mousedb,['mouse=' record.mouse]));
if mouse.typing_koki
    clr = params.color_het;
else
    clr = params.color_wt;
end



hold on
xf = linspace(0,1,1000);
yf = measures.nk_rm{1}*xf.^measures.nk_n{1}./(measures.nk_b{1}^measures.nk_n{1} +xf.^measures.nk_n{1});
plot(100*xf,yf+measures.rate_spont{1},'-','Color',clr);
errorbar(100*measures.curve{1}(1,:),measures.curve{1}(2,:),measures.curve{1}(4,:),'Color',clr,'LineStyle','none')
xlim([0 100])
yl = ylim();
ylim([0 yl(2)])
plot(xlim(),measures.rate_spont{1}*[1 1],'--k')
%c50 line
ind = find(xf>measures.c50{1},1);
plot(100*measures.c50{1}*[1 1], [0  measures.rate_spont{1}+yf(ind)] ,'m');
set(gca,'xtick',[0 round(100*measures.c50{1}) 100])
cXX = @(f,b,n) ((f * b^n)/(b^n+1-f))^(1/n);
c25 = cXX(0.25,measures.nk_b{1},measures.nk_n{1});
c75 = cXX(0.75,measures.nk_b{1},measures.nk_n{1});
ind25 = find(xf>c25,1);
ind75 = find(xf>c75,1);
plot(100*[xf(ind25) xf(ind25)],[0 yf(ind25)+measures.rate_spont{1}],'color',[0 0.5 0]);
plot(100*[xf(ind75) xf(ind75)],[0 yf(ind75)+measures.rate_spont{1}],'color',[0 0.5 0]);
yl = ylim();
w = (yl(2)-yl(1))*0.05;
h = yl(2)-4*w;
ps = polyshape( 100*[xf(ind25) xf(ind75) xf(ind75) xf(ind25) xf(ind25)],[h h h+w h+w h]);
plot(ps,'FaceColor',[0 0.5 0],'FaceAlpha',0.5,'LineSTyle','none');

text( (xf(ind25)+xf(ind75))/2*100,h+2*w,[num2str(round(100*measures.dynamic_range{1})) '%'] ,...
    'VerticalAlignment','bottom','HorizontalAlignment','center','fontsize',get(gca,'fontsize'))
ylabel('Rate (sp/s)');
xlabel('Contrast (%)')
end


function compute_response_histogram(db)
r = [];
for i = 1:length(db)
    record = db(i);
    for m = 1:length(record.measures)
        measure = record.measures(m);
        if isempty(measure) || ~isfield(measure,'variable') || ~strcmp(measure.variable,'angle')
            continue
        end
        r = [r measure.response{1}]; %#ok<AGROW>
    end % m
end % i
histogram(r)
end

function db = recompute_orientation_measures(db)
n_shuffles = 100;
random_stream = RandStream('mt19937ar','Seed',0); %#ok<NASGU>

i = 1;
while i < length(db)
    record = db(i);
    if isempty(record.measures)
        db(i) = [];
        continue
    end
    
    measure = record.measures(1);
    if isempty(measure) || ~isfield(measure,'variable') || ~strcmp(measure.variable,'angle')
        db(i) = [];
        continue
    end
    for m = 1:length(record.measures)
        measure = record.measures(m);
        if isempty(measure) || ~isfield(measure,'variable') || ~strcmp(measure.variable,'angle')
            continue
        end
        angles = measure.range{1};
        spike_counts = round((measure.response{1} + measure.rate_spont{1}) * 10);
        total_spikes = sum(spike_counts(:));
        orientation_selectivity_index = nan;
        shuffled_orientation_selectivity_indices = nan(1,n_shuffles);
        if ~isempty(angles) && numel(angles) == numel(spike_counts) && ...
                all(isfinite(spike_counts(:)) & spike_counts(:) >= 0) && total_spikes > 0
            orientation_selectivity_index = ...
                compute_orientation_selectivity_index(angles, spike_counts/10-measure.rate_spont{1});
            n_directions = numel(angles); %#ok<NASGU>
            % Assign each pooled spike independently to a tested direction.
            for shuffle = 1:n_shuffles
                % shuffling all spikes (but breaks up bursts)
                % spike_directions = randi(random_stream,n_directions,total_spikes,1);
                % shuffled_spike_counts = accumarray(spike_directions,1,[n_directions 1]);
                % shuffled_orientation_selectivity_indices(shuffle) = ...
                %     compute_orientation_selectivity_index(angles, shuffled_spike_counts/10-measure.rate_spont{1});

                % shuffling orientations
                shuffled_orientation_selectivity_indices(shuffle) = ...
                    compute_orientation_selectivity_index(...
                    angles(randperm(length(angles))), spike_counts/10-measure.rate_spont{1});
            end % shuffle
        end
        shuffled_orientation_selectivity_index = ...
            mean(shuffled_orientation_selectivity_indices,'omitnan');
        record.measures(m).orientation_selectivity_index{1} = ...
            orientation_selectivity_index;
        record.measures(m).orientation_selectivity_index_shuffle_corrected{1} = ...
            orientation_selectivity_index - shuffled_orientation_selectivity_index;
        db(i) = record;
    end
    i = i + 1;

end
logmsg(['Recomputed orientation_selectivity_index, shuffled OSI, and ' ...
    'shuffle-corrected OSI'])
end
