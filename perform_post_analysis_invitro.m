% perform_post_analysis_invitro
%
% sheetname 2404_5 has file info at wrong position
%
% 2024-2026, Alexander Heimel

params = ax_default_parameters(); %#ok<*UNRCH>
return

%% Import data from axgd files
params = ax_default_parameters(); %#ok<*UNRCH>
folders = dir(fullfile(params.data_path,'2024*'));
count = 1;
db = [];
for f = 1:length(folders)
  experimental_date = folders(f).name;
  files = dir(fullfile(folders(f).folder,experimental_date,'*.axgd'));

  for i = 1:length(files)
      %      db(count).mouse = '';
      db(count).date = experimental_date;
      db(count).experiment = '23.35.06';
      db(count).datatype = 'ax';
      db(count).test = files(i).name(10:12);
      db(count).experimenter = 'Louis Douin';
      db(count).comment = '';
      %      db(count).stimulation_frequency = [];
      %      db(count).stimulation_amplitude_mA = [];
      db(count).measures = [];

      count = count + 1;
  end


end % f

%% Import mice from excel workbook
dates = readmatrix(params.excel_workbook,'Sheet',"Normalised EPSCs",'Range','A2:A15');
ind = find(~isnan(dates));
dates = string(num2str(dates(ind)));
mice = readmatrix(params.excel_workbook,'Sheet',"Normalised EPSCs",'Range','E2:E15');
mice = mice(ind);
for i = 1:length(dates)
    mouse_db(i).date = dates{i};
    mouse_db(i).mouse = num2str(mice(i));
end


%% Import data from excel workbok
cell_db = [];
sheets = sheetnames(params.excel_workbook);
count = 1;
for i = 1:length(sheets)
    sheetname = sheets{i};
    if isempty(regexp(sheetname,'\d\d\d\d_[\d]+','once'))
        continue
    end
    cell_db(count).cellname = sheetname;
    filename_base = num2str(readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','A2:A2'));
    cell_db(count).date = filename_base;
    cell_db(count).mouse = mice(strmatch(cell_db(count).date,dates)); %#ok<MATCH2>
    

    cell_db(count).cellnumber = num2str(readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','C2:C2'));
    cell_db(count).series_resistance = readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','A5:A5');
    cell_db(count).capacitance = readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','B5:B5');
    cell_db(count).vm_mV = readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','C5:C5');
    if ~strcmp([filename_base([7 8 5 6]) '_' cell_db(count).cellnumber],sheetname)
        errormsg(['Sheetname ' sheetname ' and info on sheet are not consistent'])
    end

    cell_db(count).filenumbers = readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','Q2:Q30')';
    cell_db(count).normalized_epsc_excel = readmatrix(params.excel_workbook,'Sheet',sheetname,'Range','R2:R30')' ;
    ind = find(~isnan(cell_db(count).filenumbers));
    n_stimuli = length(ind);
    cell_db(count).filenumbers = cell_db(count).filenumbers(ind);
    cell_db(count).normalized_epsc_excel = cell_db(count).normalized_epsc_excel(ind);
    stimulation_params = readcell(params.excel_workbook,'Sheet',sheetname,'Range','P2:P30')';
    stimulation_params = stimulation_params(ind);
    cell_db(count).stimulation_amplitude_mA = NaN(1,n_stimuli);
    cell_db(count).stimulation_frequency = NaN(1,n_stimuli);
    for j = 1:n_stimuli
        if ismissing(stimulation_params{j})
            continue
        end
        ind2 = regexp(stimulation_params{j},'Hz');
        cell_db(count).stimulation_frequency(j) = str2double(stimulation_params{j}(1:ind2-1));
        ind1 = regexp(stimulation_params{j},'[\d]+\s*mA');
        ind2 = regexp(stimulation_params{j},'mA');
        cell_db(count).stimulation_amplitude_mA(j) = str2double(stimulation_params{j}(ind1:ind2-1));
    end
    
    cell_db(count)
    count = count + 1;
end

%% Merge databases into table
%tbl = 
n_measurements = length(db);
for i=1:n_measurements
    db(i).mouse = 'unknown';
    db(i).cellname = 'unknown';
    cell_records = cell_db(find_record(cell_db,['date=' db(i).date]));
    if isempty(cell_records)
        logmsg(['Cannot find any cell for ' db(i).date])
        continue
    end
    found = false;
    for j=1:length(cell_records)
        ind_stim = find(cell_records(j).filenumbers == str2double(db(i).test) );
        if ~isempty(ind_stim)
            cell_record = cell_records(j);
            found = true;
            break;
        end
    end
    if ~found
        logmsg(['Cannot find stimulus info for ' db(i).date ' ' db(i).test])
        continue
    end
    db(i).cellname = cell_record.cellname;
    db(i).stimulation_amplitude_mA = cell_record.stimulation_amplitude_mA(ind_stim);
    db(i).stimulation_frequency = cell_record.stimulation_frequency(ind_stim);
    db(i).series_resistance = cell_record.series_resistance;
    db(i).capacitance = cell_record.capacitance;
    db(i).vm_Mv = cell_record.vm_mV;
    db(i).short_term_depression_excel = (100-cell_record.normalized_epsc_excel(ind_stim))/100;
    

    ind_mouse = find_record(mouse_db,['date=' db(i).date]);
    if isempty(ind_mouse)
        logmsg(['Cannot find mouse for ' db(i).date ])
        continue
    end
    db(i).mouse = mouse_db(ind_mouse).mouse;
end
logmsg('Merged databases.')


%% Add recordings from extra mice to db  
if 0
    load('ax_db.mat','db')
    params = ax_default_parameters();
    extracells = readtable(fullfile(params.data_path,'extra_mice_data_20240606.xlsx'));
    for i=1:height(extracells)
        db(end+1).mouse = num2str(extracells.mouse(i));
        db(end).date = num2str(extracells.date(i));
        db(end).cellname = extracells.cellname{i};
        db(end).test = extracells.test{i};
        db(end).stimulation_frequency = extracells.stimulus_frequency(i);
        db(end).stimulation_amplitude_mA = extracells.stimulus_amplitude_mA(i);
        db(end).experimenter = 'Louis Douin';
        db(end).datatype = 'ax';
        db(end).experiment = '23.35.06';
    end
end

%% Load measurement db and convert measurement db into table 
load('ax_db.mat','db')

% Add mice genotype information

heterozygous_mice = {'101180','101185','102281','102284'};
wildtype_mice = {'99936','100613','100614','101179','101184','102280','102285'};
unknown_mice = {'99935'};

for i=1:length(db)
    if isempty(db(i).measures)
        continue
    end
    if ismember(db(i).mouse,heterozygous_mice)
        db(i).measures.is_heterozygous = true;
        db(i).measures.is_wildtype = false;
    elseif ismember(db(i).mouse,wildtype_mice)
        db(i).measures.is_heterozygous = false;
        db(i).measures.is_wildtype = true;
    else
        db(i).measures.is_heterozygous = false;
        db(i).measures.is_wildtype = false;
    end
end %i

% Convert to tbl
ind = find_record(db,'stimulation_amplitude_mA>0');
db = db(ind);

measures = [db.measures];
tbl = struct2table(measures);

% Sanatize table for saving into excel sheet
flds = fields(tbl);
for i=1:length(flds)-2
    fld = flds{i};
    if iscell(tbl.(fld))
        try
            tbl.(fld) = string(tbl.(fld));
        catch
            tbl.(fld) = [];
        end
    elseif ismatrix(tbl.(fld)) && ~isvector(tbl.(fld))
        tbl.(fld) = [];

    end
end

tbl.mouse = categorical(tbl.mouse);
tbl.cellname = categorical(tbl.cellname);

for i=1:height(tbl)
    for k = 1:10
        if length(measures(i).epsc_amplitude)<k
            val = NaN;
        else
            val = measures(i).epsc_amplitude(k)*1e12;
        end
        tbl.(['epsc' num2str(k,'%02d') '_amplitude_pA'])(i) = val;
    end
    for k = 1:10
        if length(measures(i).epsc_amplitude)<k
            val = NaN;
        else
            val = measures(i).epsc_amplitude(k)*1e12;
        end
        tbl.(['epsc' num2str(k,'%02d') '_amplitude_norm'])(i) = val/tbl.first_epsc_amplitude_pA(i);
    end
end

logmsg([num2str(height(tbl)) ' records in table.'])


% Apply exclusion criteria and write to excel sheet
params = ax_default_parameters();


 ind = tbl.median_trough_time>0.02;  %0.02
 logmsg(['Too long trough times in ' num2str(sum(ind)) ' records'])
 tbl(ind,:) = [];

 % ind = tbl.median_trough_time<0.003; % 0.003
 % logmsg(['Too short trough times in ' num2str(sum(ind)) ' records'])
 % tbl(ind,:) = [];

ind = tbl.first_epsc_amplitude_pA>-tbl.rms_pA*params.minimum_snr_epsc_amplitude;
logmsg(['Too small EPSCs wrt noise in ' num2str(sum(ind)) ' records'])
tbl(ind,:) = [];


% ind = tbl.first_epsc_amplitude_pA>-10;
% logmsg(['Too small EPSCs wrt absolute threshold in ' num2str(sum(ind)) ' records'])
% tbl(ind,:) = [];


ind = tbl.median_epsc_amplitude_pA<-10000; %10000
logmsg(['Too large EPSCs in ' num2str(sum(ind)) ' records'])
tbl(ind,:) = [];

% ind = tbl.intertrial_interval<0.1; % not enough time between trials, but probably intertrial time is not recorded
% logmsg(['Not enough intertrial time in ' num2str(sum(ind)) ' records'])
% tbl(ind,:) = [];

 % ind = tbl.rms_pA>1000; %10000
 % logmsg(['Too much noise in ' num2str(sum(ind)) ' records'])
 % tbl(ind,:) = [];

logmsg('Removing some cells because of missed action potentials or funky EPSC shapes')

ind = tbl.date=="20240425" & tbl.test=="033"; % weird double dip (starting APs?)
tbl(ind,:) = [];

ind = tbl.date=="20240501" & tbl.test=="039"; % weird double dip (starting APs?)
tbl(ind,:) = [];

ind = tbl.date=="20240508" & tbl.test=="037"; % action potentials in later stimuli
tbl(ind,:) = [];

ind = tbl.date=="20240502" & tbl.test=="077"; % action potentials in later stimuli
tbl(ind,:) = [];
ind = tbl.date=="20240502" & tbl.test=="078"; % action potentials in later stimuli
tbl(ind,:) = [];
ind = tbl.date=="20240502" & tbl.test=="079"; % action potentials in later stimuli
tbl(ind,:) = [];

 ind = tbl.date=="20240605" & tbl.test=="062"; %  no EPSC present there
 tbl(ind,:) = [];

 ind = tbl.date=="20240425" & tbl.test=="005"; %  misses EPSC (analysis can be improved)
 tbl(ind,:) = [];

 ind = tbl.date=="20240502" & tbl.test=="039"; %  no EPSC present there
 tbl(ind,:) = [];


logmsg('Removing a cell that was recorded twice')
ind = tbl.date=="20240604" & tbl.test<"026"; % cell done twice, large artefact first time?
tbl(ind,:) = [];

logmsg([num2str(height(tbl)) ' records in table after applying exclusion criteria'])

% writetable(tbl,'measurements.xlsx','WriteMode','replacefile')
logmsg('Wrote measurements db to measurements.xlsx')

