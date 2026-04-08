function params = ax_default_parameters(record)
%ax_default_paramters Contains default parameters for axograph analysis
%
%  PARAM = ax_default_parameters([RECORD])
%
%  Edit processparams_local for local and temporary edits to these default
%  parameters.
%
% 2024, Alexander Heimel 

if nargin<1
    record = [];
end

% General
params = struct;
params.data_path = 'Data\Group2';
params.excel_workbook = fullfile(params.data_path,'Copy of Group2 data_new genotyping.xlsx');
params.detrend_current = true;
params.lowpass_freq = 1000;
params.lowpass_filter = false;
params.voltage_threshold = 0.25;
params.testpulse_duration = 0.040;
params.relative_current_threshold = 0.25;
params.taper_artefact = false;
params.pulse_duration = 0.0007;
params.baseline_time_after_pulse = [0.001 0.005]; % was [0.002 0.005]
params.baseline_time_before_pulse = [-0.02 -0.01]; % for computing RMS

params.n_pulses_per_stimulus = 10;
if ~isempty(record) && ...
        datetime(record.date,'format','yyyyMMdd')>datetime('20240515','format','yyyyMMdd') && ...
        record.stimulation_frequency == 10
    params.n_pulses_per_stimulus = 5; % only short trains were possible with new license
end

params.median_filter = false;
params.median_filter_width  = 0.002;
params.spike_threshold = 5000E-12;
params.minimum_snr_epsc_amplitude = 2; %  number of times median EPSC amplitude has to exceed RMS
params.minimum_intertrial_interval = 0.5; % [0.1] minimum time between trials needed for recovery

params.color_wt = [0.7 0.7 0.7];
params.color_het = [1 0 0];

% Load processparams_local. Keep at the end
if exist('processparams_local.m','file')
    params = processparams_local( params );
end