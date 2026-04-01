function results_axtestrecord( record )
%results_axtestrecord Shows results of axograph experiment
%
% results_axtestrecord( RECORD )
%
% 2024, Alexander Heimel

%%
global measures global_record %#ok<GVMIS>
global_record = record;
evalin('base','global measures');
evalin('base','global global_record');

params = ax_default_parameters( record );

measures = record.measures;

if isempty(measures) 
    logmsg('No measures. Run analysis first');
    return
end

%%
figure('Name','Results','NumberTitle','off')
subplot(3,1,1)
hold on
title([record.date ' ' record.test ', ' num2str(record.stimulation_frequency) ' Hz, ' num2str(record.stimulation_amplitude_mA) ' mA']);
plot(measures.time_from_trial_start,measures.current_averaged*10^12,'k-');
plot(measures.time_baseline,measures.baseline*10^12,'og')
plot(measures.trough_time,measures.trough*10^12,'or')

xl = xlim;
xlim([params.testpulse_duration xl(2)])

for i = 1:measures.n_pulses_per_stimulus
    plot(measures.pulse_time_from_trial_start(i)*[1 1],ylim,'-','Color',[0.7 0.7 0.7])
end
xlabel('Time (s)')
ylabel('Current (pA)')

subplot('position',[0.1 0.1 0.3 0.4])
hold on
for i = 1:measures.n_pulses_per_stimulus
    plot(10^3*(measures.time_from_trial_start-measures.pulse_time_from_trial_start(i)),...
        10^12*(measures.current_averaged - measures.baseline(i)),'-');
end
xlim([-0.005 0.05]*1000)
ylabel('Current (pA)')
xlabel('Time (ms)')

subplot(3,2,4)
bar(measures.epsc_amplitude*10^12)
xlabel('Pulse');
ylabel('EPSC Amplitude (pA)');
box off


subplot(3,2,6)
bar(measures.epsc_amplitude_norm)
xlabel('Pulse');
ylabel('Rel. EPSC Amplitude');
box off

if measures.intertrial_interval<params.minimum_intertrial_interval
    logmsg(['Too small or negative intertrial interval of ' num2str(measures.intertrial_interval) ' for record ' recordfilter(record)])
end



logmsg('Measures available in workspace as ''measures'', record as ''global_record''.');