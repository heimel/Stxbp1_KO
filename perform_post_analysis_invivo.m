% perform_post_analyses. 
%
% Run first section first, before running individual sections
%
% To run with original data, add to processparams_local.m in MATlAB path:
% params.experimentpath_localroot = '\\vs03.herseninstituut.knaw.nl\VS04-CSF-3\Cazemier';
% params.databasepath_localroot = '\\vs03.herseninstituut.knaw.nl\VS04-CSF-3\Cazemier\Stxbp1_KO\Data_collection\20.20.02';
%
% 2021-2026, Alexander Heimel
%

experiment('20.20.02');
host('nin380');
filename = 'Databases\ec.mat';
[db,filename] = load_testdb(filename);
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
    disp(['Working on record ' num2str(i) ' of ' num2str(length(ind))])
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
%% Get stim params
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
