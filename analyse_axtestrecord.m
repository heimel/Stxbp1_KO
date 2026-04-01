function record = analyse_axtestrecord( record, verbose)
%analyse_axograph. Computes short term depression from axograph data
%
%  RECORD = analyse_axograph( RECORD, VERBOSE=true)
%
% 2024, Alexander Heimel
%

if nargin<2 || isempty(verbose)
    verbose = true;
end

file = [record.date ' ' record.test '.axgd'];
pth = fullfile('Data','Group2',record.date);

logmsg(['Analyzing ' recordfilter(record)]);


if ~exist(fullfile(pth,file),'file')
    errormsg(['No file ' fullfile(pth,file)]);
    return
end

params = ax_default_parameters( record );

%measures = record.measures;
measures = [];
measures.mouse = record.mouse;
measures.cellname = record.cellname;
measures.date = record.date;
measures.test = record.test;
measures.stimulation_amplitude_mA = record.stimulation_amplitude_mA;
measures.stimulation_frequency = record.stimulation_frequency;

record.measures = [];

addpath('C:\Users\heimel.HERSENINSTITUUT\OneDrive\GitHub\CWRUChielLab\importaxographx');



nChannels = 2;

[data, hd] = importaxographx(fullfile(pth,file));

% Optionally convert the data from episodic format to continuous format
logmsg('NEXT LINE SHOULD HAVE BEEN OMITTED');
[data, hd] = episodic2continuous(data, hd, nChannels);

time = data(:,1);
current = data(:,2);
voltage = data(:,3);

% Sample time and frequency
dt = median(diff(time)); 
Fs = 1/dt;

%% Plot raw data

% Column 1 is time, and other columns are the channel data
timeTitle = hd.YCol(1).title;
channelTitles = convertCharsToStrings({hd.YCol(2:end).title});

% Plot all channels
if verbose
    figure('Name','Raw trace','NumberTitle','off');
    for i = 1 : nChannels
        h(i) = subplot(nChannels, 1, i); %#ok<AGROW>
        plot(data(:,1), data(:,i+1));
        ylabel(channelTitles(i));
    end
    xlabel(h(end), timeTitle);

    set(h, 'box', 'off');
    set(h(1:end-1), 'xcolor', 'w');
    set(h(1:end-1), 'xtick', []);

    linkaxes(h, 'x');
end

%% Detect trials
voltage_median = median(voltage);
voltage_std = std(voltage);
ind = find(abs(voltage-voltage_median)<3*voltage_std);
p = polyfit(time(ind), voltage(ind), 1);
fitted_values = polyval(p, time);
voltage = voltage - fitted_values;

voltage_median = median(voltage);
voltage_min = min(voltage);
voltage_threshold = voltage_median + params.voltage_threshold * (voltage_min-voltage_median);
voltage_below = (voltage<voltage_threshold);
voltage_change = diff(voltage_below);
ind_trial_start = find(voltage_change==1) - round(0.003/dt);
%time_trial_start = data(ind_trial_start,1);
% trial_duration = median(diff(time_trial_start));
% trial_duration_samples = round(trial_duration/dt);
% time_trial_end = time_trial_start + trial_duration;
n_trials = length(ind_trial_start);

if n_trials>10 && n_trials<15
    logmsg(['Number of trials is ' num2str(n_trials) ' instead of 10 in record ' recordfilter(record) '. Tried to fix it.']);
    d = diff(ind_trial_start);
    dd = ind_trial_start - median(d)*(0:9);
    ind_shift = mode(dd(:));
    ind_trial_start = ind_shift + median(d)*(0:9)';
    n_trials = length(ind_trial_start);
elseif n_trials~=10
    errormsg(['Number of trials is ' num2str(n_trials) ' instead of 10 in record ' recordfilter(record)]);
    return
end


%% Detrend current

if params.detrend_current
    for i = 1:3 % detrend 3 times
        current_median = median(current);
        current_std = std(current);
        ind = find(abs(current-current_median)<3*current_std);
        p = polyfit(time(ind), current(ind), 1);
        fitted_values = polyval(p, time);
        current = current - fitted_values;
    end
end

%% Detect and remove testpulses
testpulse_duration_samples = round(params.testpulse_duration/dt);
testpulses = zeros(n_trials,testpulse_duration_samples);
for i=1:n_trials
        testpulses(i,:) = current(ind_trial_start(i):ind_trial_start(i)+testpulse_duration_samples-1);
end
testpulse = median(testpulses,1);
baseline = mean(testpulse(end-5:end));
testpulse = testpulse - baseline;

% Remove testpulse
testpulse_norm = testpulse/norm(testpulse);
for i = 1:n_trials
    ind_testpulse = ind_trial_start(i):ind_trial_start(i)+length(testpulse)-1;
    current(ind_testpulse) = current(ind_testpulse) - (testpulse_norm)*current(ind_testpulse)*testpulse_norm';
end

if verbose
    figure('Name','Testpulse removed','NumberTitle','off');
    subplot(2,1,1);
    plot(time,current)
    box off
    xlabel('Time')

    % Plot testpulse
    subplot(2,1,2)
    title('Testpulse')
    hold on;
    for i=1:n_trials
        plot(dt*(0:size(testpulses,2)-1), testpulses(i,:));
    end
    plot(dt*(0:size(testpulses,2)-1), testpulse,'ko-','linewidth',3);
    xlabel('Time')
end

%% Detect artefacts
measures.n_pulses_per_stimulus = params.n_pulses_per_stimulus;
n_pulses = measures.n_pulses_per_stimulus * n_trials;
pulse_duration_samples = round(params.pulse_duration/dt);
%pulse_duration = pulse_duration_samples * dt;

current_median = median(current);
current_max = max(current);
current_min = min(current);
if abs(current_max-current_median)>abs(current_min-current_median)
    check_above = true;
    current_threshold = current_median + params.relative_current_threshold * (current_max - current_median);
else
    check_above = false;
    current_threshold = current_median + params.relative_current_threshold * (current_min - current_median);
end
%current_std = std(current);

found = false;
tries = 0;
flipped = false;
while tries<10 && ~found 
    if check_above
        current_above = (current>current_threshold);
        current_change = diff(current_above);
    else
        current_below = (current<current_threshold);
        current_change = diff(current_below);
    end
    ind_pulse_start = find(current_change>0 );
    ind_pulse_start = ind_pulse_start - round(0.00008/dt);
    if length(ind_pulse_start) ==  n_pulses
        found = true;
    elseif length(ind_pulse_start) >  n_pulses
        current_threshold = current_median + 1.25 * (current_threshold-current_median);
    elseif length(ind_pulse_start) <  n_pulses
        current_threshold = current_median + 0.75 * (current_threshold-current_median);
    end
    tries = tries + 1;

    if ~found && tries==10 && ~flipped
        flipped = true;
        tries = 0;
        check_above = ~check_above;
        if check_above
            current_threshold = current_median + params.relative_current_threshold * (current_max - current_median);
        else
            current_threshold = current_median + params.relative_current_threshold * (current_min - current_median);
        end
        logmsg(['Flipped detection threshold to check above = ' num2str(check_above)])
    end
end

if ~found
    ind_pulse_start = autocorrect_pulse_starts(ind_pulse_start,n_trials,measures.n_pulses_per_stimulus,dt);
    if isempty(ind_pulse_start)
        errormsg(['Inconsistent number of pulses detected in record ' recordfilter(record) '. Could not fix it.'])
        return
    else
        logmsg(['Inconsistent number of pulses detected in record ' recordfilter(record) '. Tried to fix it.'])
    end
end

time_between_pulses = median(diff(time(ind_pulse_start(1:measures.n_pulses_per_stimulus))));
measures.stimulation_frequency_actual = 1 / time_between_pulses;
%trial_duration = 0.1 +
%(measures.n_pulses_per_stimulus+1)*time_between_pulses; CHANGED
trial_duration = measures.n_pulses_per_stimulus*time_between_pulses + 0.1;
trial_duration_samples = round(trial_duration/dt);

measures.intertrial_interval = median(diff(ind_trial_start*dt)) - trial_duration + 0.1;
if measures.intertrial_interval<params.minimum_intertrial_interval
    logmsg(['Too small or negative intertrial interval of ' num2str(measures.intertrial_interval) ' for record ' recordfilter(record)])
end

artefacts = zeros(n_pulses,pulse_duration_samples);
for i = 1:n_pulses
    artefacts(i,:) = current(ind_pulse_start(i):ind_pulse_start(i)+pulse_duration_samples-1);
end
artefact = median(artefacts,1);
baseline = mean(artefact(1:3));
artefact = artefact - baseline;

if params.taper_artefact
    taper = ones(size(artefact));
    n = ceil(length(artefact)/3);
    taper(end-n+1:end) = linspace(1,0,n);
    artefact = artefact .* taper;
end

%% Remove artefact
artefact_norm = artefact/norm(artefact);
for i = 1:n_pulses
    ind_artefact = ind_pulse_start(i):ind_pulse_start(i)+length(artefact)-1;
    mx = 0;
    mx_j = 0;
    for j = -2:2
        x = artefact_norm*current(ind_artefact+j);
        if x>mx
            mx = x;
            mx_j = j;
        end
    end

    current(ind_artefact+mx_j) = current(ind_artefact+mx_j) - (artefact_norm)*current(ind_artefact+mx_j)*artefact_norm';
end

if verbose
    figure('Name','Artefact removal','NumberTitle','off');
    % Plot artefacts
    subplot(2,2,1)
    hold on;
    for i=1:size(artefacts,1)
        plot(dt*(0:size(artefacts,2)-1), artefacts(i,:)*1e12);
    end
    plot(dt*(0:size(artefacts,2)-1), artefact*1e12,'ko-','linewidth',3);
    xlabel('Time (s)')
    ylabel('Artefact current (pA)')

    subplot(2,2,2)
    plot(time,current*1E12);
    xlabel('Time')
    ylabel('Current after artefact rem. (pA)')

end

%% Compute RMS
rms = zeros(n_trials-1,1);
if verbose
    subplot(2,2,3)
    ylabel('Baseline current (pA)')
    xlabel('Time before pulse')
    hold on
end
for i=1:n_trials-1
    baseline_ind = ind_trial_start(i+1)+round(params.baseline_time_before_pulse(1)/dt): ind_trial_start(i+1)+round(params.baseline_time_before_pulse(2)/dt);
    rms(i)=std(current(baseline_ind));
    if verbose
        plot((0:length(baseline_ind)-1)*dt+params.baseline_time_before_pulse(1),current(baseline_ind)*1E12);
    end
end
measures.rms_pA = mean(rms)*1E12;
if verbose
    xl = xlim;
    yl = ylim;
    text(mean(xl),yl(1),[num2str(measures.rms_pA,2) ' pA'],'VerticalAlignment','bottom','HorizontalAlignment','center')
end


%% Low pass filtering

if params.lowpass_filter
    current = lowpass(current,params.lowpass_freq,Fs);
    % figure;
    % hold on;
    % plot(time,current,'k-')
end

%% Averaging over trials

% Add padding in case recording stopped a little early
if size(current,1)<ind_trial_start(end)+trial_duration_samples-1
    current(end+1:ind_trial_start(end)+trial_duration_samples-1) = NaN;
end

currents_per_trial = zeros(n_trials,trial_duration_samples);
for i = 1:n_trials
    currents_per_trial(i,:) = current(ind_trial_start(i):ind_trial_start(i)+trial_duration_samples-1);
end

% Check for spikes
ind = find(max(abs(currents_per_trial),[],2)>params.spike_threshold);
if length(ind)==n_trials
    logmsg(['Action potentials in every trial in record ' recordfilter(record)]);
%    currents_per_trial(ind,:) = [];
    currents_per_trial(ind,:) = NaN;
elseif ~isempty(ind)
    logmsg(['Action potentials in some trials in record ' recordfilter(record) '. Removing these trials from analysis.']);
%    currents_per_trial(ind,:) = [];
    currents_per_trial(ind,:) = NaN;
end

if measures.intertrial_interval < params.minimum_intertrial_interval
    logmsg('Using only first trial, because intertrial interval is below minimum. Adjust minimum_intertrial_interval if necessary.')
    current_averaged = currents_per_trial(1,:);
else
    current_averaged = mean(currents_per_trial,1,'omitnan');
end

if params.median_filter
    current_averaged = medfilt1(current_averaged,round(params.median_filter_width/dt));
end

time_from_trial_start = (0:trial_duration_samples-1)*dt;
ind_pulse_from_trial_start = round(median(reshape(ind_pulse_start,measures.n_pulses_per_stimulus,n_trials)'-ind_trial_start,1));

if std(diff(ind_pulse_from_trial_start))> 0.005/dt
    errormsg(['Too much variation in pulse times in record ' recordfilter(record)]);
    return
end

%% Get baselines and troughs
measures.baseline = zeros(measures.n_pulses_per_stimulus,1);
measures.trough = zeros(measures.n_pulses_per_stimulus,1);

for i = 1:measures.n_pulses_per_stimulus
    ind1 = ind_pulse_from_trial_start(i) + round(params.baseline_time_after_pulse(1)/dt);
    ind2 = ind_pulse_from_trial_start(i) + round(params.baseline_time_after_pulse(2)/dt);
    if ind2>length(current_averaged)
        errormsg(['Detect pulse is too late in record ' recordfilter(record)]);
        return;
    end

    [measures.baseline(i),ind] = max(current_averaged(ind1:ind2));
    ind_baseline = ind_pulse_from_trial_start(i) + round(params.baseline_time_after_pulse(1)/dt) + ind -1;
    measures.time_baseline(i) = time_from_trial_start(ind_baseline  );
    ind_pulse_end = ind_pulse_from_trial_start(i) + round(1/measures.stimulation_frequency_actual/dt) - round(0.002/dt) ;
    
    measures.median_baseline_end(i) = median(current_averaged(ind_pulse_end-round(0.005/dt):ind_pulse_end-round(0.001/dt)));
    measures.std_baseline_end(i) = std(current_averaged(ind_pulse_end-round(0.005/dt):ind_pulse_end-round(0.001/dt)));

    [measures.trough(i),ind]= min(current_averaged(ind_baseline:ind_pulse_end));
    measures.trough_time(i) = time_from_trial_start(ind_baseline+ind-1);
    measures.epsc_amplitude(i) = measures.trough(i) - measures.baseline(i);
end
measures.first_epsc_amplitude_pA = measures.epsc_amplitude(1)*10^12;
measures.median_epsc_amplitude_pA = median(measures.epsc_amplitude,'omitnan')*10^12;
measures.epsc_amplitude_norm = measures.epsc_amplitude / measures.epsc_amplitude(1);
if record.stimulation_frequency <= 10
    measures.short_term_depression = 1 - measures.epsc_amplitude_norm(5);
else
    measures.short_term_depression = 1 - measures.epsc_amplitude_norm(10);
end

measures.time_from_trial_start = time_from_trial_start;
measures.current_averaged = current_averaged;
measures.pulse_time_from_trial_start = time_from_trial_start(ind_pulse_from_trial_start);

trough_times = measures.trough_time-measures.pulse_time_from_trial_start;
measures.median_trough_time = median(trough_times(~isnan(measures.epsc_amplitude)),'omitnan');

measures.post_stimulus_current = mean(current_averaged(ind_pulse_from_trial_start(end):end),1);
measures.post_stimulus_time = (0:length(measures.post_stimulus_current)-1)*dt;

if verbose
    subplot(2,2,4);

    t = measures.post_stimulus_time;
    y = measures.post_stimulus_current*1e12;

    plot(t,y);
    % hold on
    % [~,ind1] = min(y(1:round(0.003/dt)));
    % 
    % [~,ind2] = max(y(1:round(0.003/dt)));
    % 
    % d = diff(y);
    % s = std(d(round(end/4):end));
    % ind = find(abs(d-mean(d))>30*s);
    % ind3 = ind(end)+1;
    % ind = max([ind1 ind2 ind3]);
    % 
    % m = y(ind)
    % tb = t(ind);
    % offset = measures.post_stimulus_current(end)*1e12;
    % amp = m - offset;
    % tau = 0.0015;
    % tau = 0.006;
    % plot(t(ind:end), offset + amp*exp(-(t(ind:end)-tb)/tau))

    ylabel('Current (pA)');
    xlabel('Time from trial start (s)')
end

measures.short_term_depression_excel = record.short_term_depression_excel;
record.measures = measures;
end

function ind_new = autocorrect_pulse_starts(ind_org,n_trials,n_per_trial,dt)
if length(ind_org)<3 % nothing to correct
    ind_new = [];
    return
end

x0(1) = ind_org(1);
d = diff(ind_org);
x0(2) = mode(d);
x0(3) = (ind_org(end) - x0(1) - (n_trials)*(n_per_trial-1)*x0(2))/(n_trials-1);


x = fminsearch(@(x) costfunction(x,ind_org,n_trials,n_per_trial) ,x0);
ind_new = create_pulse_starts(x,n_trials,n_per_trial);


% figure;
% hold on
% plot([ind_org ind_org]',[zeros(length(ind_org),1),ones(length(ind_org),1)]','k')
% plot(ind_new,0.5*ones(size(ind_new)),'or');
% ylim([-3 4])
% text(0,2,['cost = ' num2str(cost)]);

if ~is_good_fit(ind_org,ind_new,dt)
    ind_new = [];
end

end

function ind = create_pulse_starts(x,n_trials,n_per_trial)
ind = x(1) + (0:n_per_trial-1)*x(2) + (0:n_trials-1)' * (x(3)+(n_per_trial-1)*x(2));
ind = ind';
ind = round(ind(:));
end

function cost = costfunction(x,ind_org,n_trials,n_per_trial)
ind_new = create_pulse_starts(x,n_trials,n_per_trial);
cost = sum(sum(normfunc(ind_org - ind_new'))); 
end

function d = normfunc(x)
w = 100; % nr of samples
d = 1 - exp(-abs(x)/w);
end

function res = is_good_fit(ind_org,ind_new,dt)
fit_range = round(0.001/dt);
fits = 0;
for i = 1:length(ind_new)
    ind = find(abs(ind_org-ind_new(i))<fit_range,1);
    if ~isempty(ind)
        fits = fits + 1;
            ind_org(ind) = []; % remove from ind to fit

    end
end    
if fits>0.8 * length(ind_new)
    res = true;
else
    res = false;
end
end
