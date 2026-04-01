% MAKE_STXBP1_FIGURES
%
% Run first section first, before running individual sections
%
% 2021-2026, Alexander Heimel
%

savefigs = false;


experiment('20.20.02');
host('nin380');

% in processparams_local.m set
% params.networkpathbase = '\\vs03.herseninstituut.knaw.nl\VS03-CSF-3\Cazemier';
% params.experimentpath_localroot = '\\vs03.herseninstituut.knaw.nl\VS03-CSF-3\Cazemier';
% params.databasepath_localroot = '\\vs03.herseninstituut.knaw.nl\VS03-CSF-3\Cazemier\Stxbp1_KO\Data_collection\20.20.02';


mousedb = load_mousedb;
WT = 1;
HET = 2;

clr{WT} = [0 0 0];
clr{HET} = [1 0 0];

faceclr{WT} = 0.7*[1 1 1];
faceclr{HET} = [1 0 0 ];

mice{WT} = mousedb(find_record(mousedb,'mouse=20.20*,(typing_koki=0|typing_cre=0)'));
mice{HET} = mousedb(find_record(mousedb,'mouse=20.20*,typing_koki=1,typing_cre=1'));

experiment('20.20.02');
host('nin380');

params = processparams_local();
root_path = params.networkpathbase;
%root_path = 'C:\Users\heimel.HERSENINSTITUUT\OneDrive\Desktop\Stxbp1_KO\Data_collection\20.20.02';
filename = fullfile(pth,'ectestdb_nin380_20.20.02.mat');

%[db,filename] = load_testdb('ec');
[db,filename] = load_testdb(filename);
set(groot,'DefaultFigureWindowStyle','normal');
set(groot, 'defaultAxesTickDir', 'out');
set(groot,  'defaultAxesTickDirMode', 'manual');
set(groot,  'defaultAxesFontSize', 20);


limit_sg = 'roc_auc,[0.95 1],snr,[5,inf]'; % the roc criterium makes sure there is a response to pathc
crit_sg = 'roc_auc>0.95,snr>5';
limit_ps = 'response_max{1},[2 inf],snr,[5 inf]';
crit_ps = 'response_max{1}>2,snr>5';


% disp('TESTING DIFFERENT CRITERIA')
limit_ps = 'response_max{1},[2 inf],zetap,[0 0.05],snr,[5 inf]';
crit_ps = 'response_max{1}>2,zetap<0.05,snr>5';


return
%% Add adaptation analysis
[db,filename] = load_testdb('ec'); %#ok<UNRCH>

ind = find_record(db,'comment=*daptation*');

for i= ind
    db(i) = ec_analyse_adaptation(db(i));
end
%save_db(db,filename);
%% Add xos analysis
%[db,filename] = load_testdb('ec');
ind = find_record(db,'comment=*ross*');
logmsg([num2str(length(ind)) ' records of cross orientation suppression']);
for i= ind
    db(i) = ec_analyse_xos(db(i));
end
%save_db(db,filename);
%% Add f1/f0 analysis
%[db,filename] = load_testdb('ec');
ind = find_record(db,'comment=*daptation*|comment=*dir*');
logmsg([num2str(length(ind)) ' records for f1/f0 analysis']);
for i= ind
    db(i) = ec_analyse_f1f0(db(i));
end
%save_db(db,filename);
%% Compute on-off offsets
%[db,filename] = load_testdb('ec');
ind = find_record(db,'stim_type=sg');
logmsg([num2str(length(ind)) ' records for on-off offset analysis']);
for i = ind
    logmsg(['Record ' num2str(i) ' of ' num2str(length(ind))]);
    db(i) = ec_analyse_onoffoffset(db(i));
end
%save_db(db,filename);
%% Compute osi for response without direction component
%[db,filename] = load_testdb('ec');
ind = find_record(db,'comment=*dir tuning*');
logmsg([num2str(length(ind)) ' records for extra osi analysis']);
for i= ind
    for m = 1:length(db(i).measures)
        for t = 1:length(db(i).measures(m).rate)
            r = db(i).measures(m).response{t};
            r = thresholdlinear(r);
            n = length(r);
            r_dir = thresholdlinear(r-r([(n/2+1):n (1:(n/2))]));
            r_ori = r - r_dir;
            osi_wo_ds = compute_orientation_selectivity_index( db(i).measures(m).range{t}, r_ori);
            osi = db(i).measures(m).orientation_selectivity_index{1};
            db(i).measures(m).osi_wo_direction_preference{t} = min([osi_wo_ds osi]);
        end
    end
end
%save_db(db,filename);
%% Add zeta test
%  zetatest from Jorrit Montijn needs to be in the path
addpath(genpath('C:\Users\heimel.HERSENINSTITUUT\Dropbox (NIN)\Software\JorritMontijn\zetatest'));
%[db,filename] = load_testdb('ec');

ind = find_record(db,'comment=*ross*');
logmsg([num2str(length(ind)) ' records of cross orientation suppression']);
for i = 1:length(ind)
    logmsg(['Working on record ' num2str(i) ' of ' num2str(length(ind))]);
    db(ind(i)) = ec_analyse_zeta( db(ind(i)), false);
end

ind = find_record(db,'comment=*contrast*');
logmsg([num2str(length(ind)) ' records of contrast tuning']);
for i = 1:length(ind)
    logmsg(['Working on record ' num2str(i) ' of ' num2str(length(ind))]);
    db(ind(i)) = ec_analyse_zeta( db(ind(i)), false);
end

ind = find_record(db,'comment=*daptation*|comment=*dir*');
logmsg([num2str(length(ind)) ' records of adaptation and direction tuning']);
for i = 1:length(ind)
    logmsg(['Working on record ' num2str(i) ' of ' num2str(length(ind))]);
    db(ind(i)) = ec_analyse_zeta( db(ind(i)), false);
end

%save_db(db,filename);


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

%% Get stim params
% [db,filename] = load_testdb('ec');
[db,filename] = load_testdb(filename);

count = 1;
clear('par');
ind = [];
for i = 1:length(db)
    measures = db(i).measures;
    if (~isempty(db(i).reliable) && db(i).reliable == 0 ) || ...
            isempty(measures) || ...
            ~isfield(measures(1),'variable') || strcmp(measures(1).variable,'angle')==0
        continue
    end
    st = getstimsfile(db(i));
    par(count) = getparameters(st.saveScript);
    ind(count) = i;
    count = count + 1;
end %i
par
%% Find typical psth
%experiment('20.20.02');
%host('nin380');
%[db,filename] = load_testdb('ec');
[db,filename] = load_testdb(filename);
db = db(find_record(db,'stim_type=sg,reliable!0,comment!*off*'));
limit = 'time_onset,[0.01 0.1],rate_peak,[2 inf],snr,[7 inf],roc_auc,[0.85 1]';
crit = 'time_onset>0.01,time_onset<0.05,rate_peak>1,snr>7,roc_auc>0.95';
%mdb = load_mousedb();
temp = load(fullfile(root_path,'Stxbp1_KO','Data_collection','20.20.02','mousedb_20.20.02.mat'));
mdb = temp.db;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');
figure
for m = indmice{WT}
    ind = find_record(db,['mouse=' mdb(m).mouse]);
    for i = ind
        measures = db(i).measures;
        measures = measures(find_record(measures,crit));
        for j = 1:length(measures)
            logmsg(['mouse=' db(i).mouse ',test=' db(i).test ',index=' num2str(measures(j).index)]);
            plot(measures(j).psth.tbins,measures(j).psth.data,'-');
            pause
        end
    end
end
%% Figure 1a Effect of STDP on gain control
[db,filename] = load_testdb(filename);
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
    exportgraphics(gca,'nfig1a.pdf');
end
%% Figure 1b Effect of STDP on XOS
make_explanation_figure_stdp_xos
%% Figure 2b Make stochastic grid stimulus
M = 128*ones(5,7,3,'uint8');
M(3,2,:)=255;
image(M)
axis image off
imwrite(M,'sg_stim.png')
%% Figure 2d RF on size
gdb = load_graphdb();
%temp = load(fullfile(root_path,'Stxbp1_KO','Data_collection','20.20.02','graphdb_20.20.02.mat'));
%gdb = temp.db;
%temp = load(fullfile(root_path,'Stxbp1_KO','Data_collection','20.20.02','Databases',groupdb_20.20.02.mat'));
%groupdb = temp.db;
groupdb = load_groupdb();
rec = gdb(find_record(gdb,'name=20.20.02 RF onsize'));
rec.limit = limit_sg;
rec.extra_options = 'nocomment,off,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both,spacepoints_y2x,25';
%compute_graphrecord(rec,[],[],groupdb);
compute_graphrecord(rec,db,[],groupdb);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig2d.pdf');
end
%% Figure 2e bottom WT
experiment('20.20.02');
host('nin380');
[db,filename] = load_testdb('ec');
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
    exportgraphics(gca,'nfig2etop.pdf');
end
%% Figure 2e bottom HET
experiment('20.20.02');
host('nin380');
[db,filename] = load_testdb('ec');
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
    exportgraphics(gca,'nfig2ebot.pdf');
end
%% Figure 2f Psth SG
mdb = load_mousedb;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');

[db,filename] = load_testdb('ec');
db = db(find_record(db,'stim_type=sg,reliable!0,comment!*off*'));
crit = crit_sg;
figure
hold on
x = [];
y = [];
count = 0;
hl = {};
h = {};
for t = [WT HET]
    tbins = [];
    data = [];
    hl{t} = [];
    for m = indmice{t}
        ind_m = find_record(db,['mouse=' mdb(m).mouse]);
        mdb(m).mouse
        for i=1:length(ind_m)
            measures = db(ind_m(i)).measures;
            measures = measures(find_record(measures,crit));
            for m = 1:length(measures)
                measure = measures(m);
                hl{t}(end+1) = measure.response_halflife;
                [m,ind] = max(measure.psth.data);
                halfresponse=find(measure.psth.data(ind:end)<((m-measure.rate_spont)/2+measure.rate_spont),1)*0.01;
                hl{t}(end) = halfresponse;
                tm = measure.psth.tbins(ind);
                tbins = [tbins measure.psth.tbins ];
                data = [data (measure.psth.data)/(m) ];
                count = count + 1;
            end % m
        end % i
    end % m
    [tbins, ind]=sort(tbins);
    data = data(ind);
    x = slidingwindowfunc(tbins,tbins,-0.4,0.01,0.4,0.03,'mean');
    y = slidingwindowfunc(tbins,data,-0.4,0.01,0.4,0.03,'mean');
    dy = slidingwindowfunc(tbins,data,-0.4,0.01,0.4,0.03,'sem');
    cx = [x fliplr(x)];
    cy = [y+dy fliplr(y-dy)];
    hh=patch(cx,cy,clr{t},'FaceColor',clr{t},'FaceAlpha',0.3,'LineStyle','none')
    h{t} = plot(x,y,'COlor',clr{t});
end % t
%axis square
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
    exportgraphics(gca,'nfig2f.pdf');
end
%% Figure 2g Response peak log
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
    exportgraphics(gca,'nfig2g.pdf');
end
disp(['mean: ' mat2str(10.^cellfun(@mean,values_y),3) ' Hz']);
disp(['s.e.m.: ' mat2str(10.^cellfun(@sem,values_y),3) ' Hz']);
%% Figure 2h Half life per unit
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 response halflife per unit'));
set(groot,'DefaultFigureWindowStyle','normal');
rec.extra_options = 'nocomment,off,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both,jitter_y,0.01,spacepoints_y2x,0.175';
rec.limit = limit_sg;
rec.test = 'ttest2';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig2h.pdf');
end
%% Figure 3 Contrast tuning
%% Figure 3a Explanation contrast tuning
experiment('20.20.02');
host('nin380');
db = load_testdb('ec');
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
h = plot(ps,'FaceColor',[0 0.5 0],'FaceAlpha',0.5,'LineSTyle','none')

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
    exportgraphics(gca,'nfig3a.pdf');
end
%% Figure 3b Mean contrast tuning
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
    exportgraphics(gca,'nfig3b.pdf');
end
%% Figure 3c C50
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 c50 per unit'));
rec.limit = limit_ps;
set(groot,'DefaultFigureWindowStyle','normal');
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig3c.pdf');
end
%% Figure 3d Dynamic range
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Dynamic range per unit'));
rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'nfig3d.pdf');
end
%% Figure 4 XOS
%% Figure 4a Stimulus

figure
[X,Y] = meshgrid(1:300,1:300);
im1 = 128 + 32*sign(sin( 0.05*(X + Y)));

axes('position',[0.2 0.7 0.25 0.25])
image(im1)
axis image off
colormap gray
exportgraphics(gca,'nfig4a1.pdf');

im2 = 128 + 32*sign(sin( 0.05*(X - Y)));

axes('position',[0.2 0.4 0.25 0.25])
image(im2)
axis image off
colormap gray
exportgraphics(gca,'nfig4a2.pdf');

axes('position',[0.2 0.1 0.25 0.25])
image(im2+im1-128)
axis image off
colormap gray
if savefigs
    exportgraphics(gca,'normaization_fig4a3.pdf');
end
%% Figure 4b1 Example xos strong suppression figure
[db,filename] = load_testdb('ec');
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
    exportgraphics(gca,'nfig4b1.pdf');
end
%% Figure 4b2 Example xos strong superlinear figure
[db,filename] = load_testdb('ec');
%record = db(find_record(db,'mouse=20.20.02.06,date=2021-01-19,test=t-5'));
%measure = record.measures(find_record(record.measures,'index=12'));
record = db(find_record(db,'mouse=20.20.02.04,date=2020-12-18,test=t-7'));
measure = record.measures(find_record(record.measures,'index=51'));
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
    exportgraphics(gca,'nfig4b2.pdf');
end
%% Calculation for Figure 4C-D
logmsg('Note that the limiting criteria have to be set explicitly here');
mdb = load_mousedb;
WT = 1;
HET = 2;
indmice{WT} = find_record(mdb,'typing_koki=0');
indmice{HET} = find_record(mdb,'typing_koki>0');

[db,filename] = load_testdb('ec');
db = db(find_record(db,'reliable!0,comment=*ross*,stim_type=stimnumber'));
crit  = crit_ps;
h = {};
r = [];
for t = [WT HET]
    tbins = [];
    data = [];
    hl{t} = [];
    r{t} = [];
    count = 1;
    for m = indmice{t}
        ind_m = find_record(db,['mouse=' mdb(m).mouse]);
        for i=1:length(ind_m)
            measures = db(ind_m(i)).measures;
            measures = measures(find_record(measures,'snr>5'));
            for m = 1:length(measures)
                measure = measures(m);
                if measure.response_max{1}>2 && measure.zetap<0.05
                    r{t}(count,:) = measure.response{1};

                    if r{t}(count,3)>r{t}(count,2)
                        temp = r{t}(count,2);
                        r{t}(count,2) = r{t}(count,3);
                        r{t}(count,3) = temp;
                    end
                    count = count + 1;
                end
            end % m
        end % i
    end % m
    r_normalized{t} = r{t}./repmat(r{t}(:,2),1,4);
end % t
logmsg('Finished calculation.')
%% Figure 4c Population response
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
    exportgraphics(gca,'nfig4c.pdf');
end
[h,p,~,stats] = ttest2(r_normalized{1}(:,3),r_normalized{2}(:,3));
disp(['Cross, ttest2, p = ' num2str(p,3) , ', t[' num2str(stats.df) '] = ' num2str(stats.tstat,3)  ])
[h,p,~,stats] = ttest2(r_normalized{1}(:,4),r_normalized{2}(:,4));
disp(['Plaid, ttest2, p = ' num2str(p,3) , ', t[' num2str(stats.df) '] = ' num2str(stats.tstat,3)  ])
%% Figure 4d Scatter responses
set(groot,'DefaultFigureWindowStyle','normal');

figure;
hold on
plot([-0.5 1.1],1+[-0.5 1.1],'k'); % linear addition
set(gca,'clipping','off');

plot([-0.5 1.1],[1 1],'k'); % XOS
h = [];
for t=1:2
    h(t) = plot( r_normalized{t}(:,3), r_normalized{t}(:,4),'ok',...
        'MarkerSize',5,'MarkerFaceColor',faceclr{t});
end
%axis equal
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
    exportgraphics(gca,'nfig4d.pdf');
end
%% Figure 4e XOSI
set(groot,'DefaultFigureWindowStyle','normal');

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 xos index per unit'));
rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
xlabel('');
text(1.5,-2.6,'Stxbp1^{Vglut2}','HorizontalAlignment','Center','FontSize',14);
if savefigs
    exportgraphics(gca,'nfig4e.pdf');
end
%% Figure 4f MI
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 xos linearity per unit'));
rec.limit = limit_ps;

rec.measures = '1/(1+1/ec:xos_linearity{1})- 1/(ec:xos_linearity{1}+1)'
rec.measurelabels = 'Masking Index (MI)';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);

if savefigs
    exportgraphics(gca,'nfig4f.pdf');
end
%% Figure 5atop example direction selective neuron WT
experiment('20.20.02');
host('nin380');
db = load_testdb('ec');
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
par = fit_direction_tuning(x,y,false)
xf = 0:360;
plot(xf,direction_tuning_dg(par,xf),'-k');
if savefigs
    exportgraphics(gca,'fig5atop.pdf');
end
%% Figure 5abot example direction selective neuron HET
experiment('20.20.02');
host('nin380');
db = load_testdb('ec');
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
par = fit_direction_tuning(x,y,false)
xf = 0:360;
plot(xf,direction_tuning_dg(par,xf),'-r');
ylim([5 20])
if savefigs
    exportgraphics(gca,'fig5abot.pdf');
end
%% Figure 5b Population tuning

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
    exportgraphics(gca,'fig5b.pdf');
end
%% Figure 5c DSI per unit
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 DSI per unit'));
limit_dir = rec.limit;
%rec.limit = limit_ps;
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig5c.pdf');
end
%% Figure 5d Direction selective neurons
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Direction selective neurons'));
%rec.limit = limit_ps;
rec.limit = dir_limit;
rec.signif_y = [2 20];
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.15 0.4]);

M = [ sum(values_y{1}==0) sum(values_y{1}==100);...
    sum(values_y{2}==0) sum(values_y{2}==100)]
p = chi2class(M);
disp(['Chi-square test p = ' num2str(p,3)]);
if savefigs
    exportgraphics(gca,'fig5d.pdf');
end
%% Figure 5e OSI per unit all units
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI per unit'));
%rec.limit = limit_ps;
rec.limit = dir_limit;

compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);

if savefigs
    exportgraphics(gca,'fig5e.pdf');
end
%% Figure 5f OSI per unit all units no direction selective
set(groot,'DefaultFigureWindowStyle','normal');

gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI per unit'));
%rec.limit = [limit_ps ',direction_selectivity_index{1},[-inf,0.33]'];
rec.limit = [dir_limit ',direction_selectivity_index{1},[-inf,0.33]'];
rec.signif_y = [2 0.9];
compute_graphrecord(rec);
title('Without\newlinedirection neurons','Fontweight','normal','FontSize',12);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig5f.pdf');
end
%% Figure 5g Orientation Selectivity Regress out direction selectivity
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 OSI vs DSI'));
rec.measures = 'ec:direction_selectivity_index{1},ec:orientation_selectivity_index{1}';
%rec.limit = limit_ps;
rec.limit = dir_limit;
compute_graphrecord(rec);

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
    exportgraphics(gca,'fig5g.pdf');
end
%% Figure 5h Orientation selective neurons
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Orientation selective neurons'));
rec.limit = [limit_ps ',direction_selectivity_index{1},[-inf,0.33]'];
compute_graphrecord(rec);
ylim([0 50]);
title('Without\newlinedirection neurons','Fontweight','normal','FontSize',12);
set(gca,'Position',[0.3 0.2 0.15 0.4]);

M = [ sum(values_y{1}==0) sum(values_y{1}==100);...
    sum(values_y{2}==0) sum(values_y{2}==100)]
p = chi2class(M);
disp(['Chi-square test p = ' num2str(p,3)]);

if savefigs
    exportgraphics(gca,'fig5h.pdf');
end
%% Figure 5i F1/F0 per unit all units
gdb = load_graphdb;
rec = gdb(find_record(gdb,'name=20.20.02 Dir F1/F0 per unit'));
rec.limit = limit_ps;
rec.style = 'level';
rec.extra_options = 'variable,angle,comment,dir tuning,markersize,4,barwidth,0.3,points_shiftx,-0.2,errorbars_sides,both';
rec.test = 'ttest2';
compute_graphrecord(rec);
set(gca,'Position',[0.3 0.2 0.2 0.5]);
if savefigs
    exportgraphics(gca,'fig5i.pdf');
end