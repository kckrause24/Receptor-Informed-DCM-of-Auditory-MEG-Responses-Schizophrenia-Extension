function R = batch_FESZ_v2(stage, subjects, decisions)
% BATCH_FESZ  Sequential batch wrapper adapted from the four original
% 11 December 2026 scripts. Pilot method; not yet MATLAB execution-tested.
% Version 2: finalisation supports an existing qc3 dataset.
% Average still creates qc2 copies only; no change to signal processing.
% Keep original scripts and data. No automatic channel/participant exclusion.
% Usage:
% R = batch_FESZ_v2('prepare', subjects); % fixed preprocessing + screening
% R = batch_FESZ_v2('screen', subjects);  % screen already verified filtered files
% R = batch_FESZ_v2('average', subjects, {{}; {'MEG0621'}; {}});
%   One explicit cell of approved bad-channel labels per participant.
%   Empty inner cell means approved to use all 102 channels.
%   Nonempty list creates a separate qc2_ copy; original remains intact.
% R = batch_FESZ_v2('finalise', subjects, decisions);
%   decisions is N-by-5 cell array: variant ('original', 'qc2' or 'qc3'),
%   ranked QC assessment, actual visual QC assessment, decision, notes.
%   Final decision is Retain / Borderline / Exclude / Pending.
%   Only use a verified averaged dataset; finalisation never implies retention.
% For each stage: inspect the returned summary and failed rows before proceeding.
% No automatic restart/overwrite of partial outputs. Do not delete data blindly.

if nargin < 3, decisions = []; end
stage = validatestring(char(stage), {'prepare','screen','average','finalise'});
subjects = string(subjects(:));
assert(~isempty(subjects) && numel(unique(subjects)) == numel(subjects), ...
    'Provide unique participant IDs.');
assert(all(~cellfun(@isempty,regexp(cellstr(subjects),'^sub-\d+A$','once'))), ...
    'Expected IDs such as sub-2326A.');
if strcmp(stage,'average')
    assert(iscell(decisions) && numel(decisions)==numel(subjects) && ...
        all(cellfun(@iscell,decisions(:))), ...
        'Supply one explicit cell of approved bad-channel labels per subject.');
elseif strcmp(stage,'finalise')
    assert(iscell(decisions) && isequal(size(decisions),[numel(subjects),5]), ...
        'Supply N-by-5 cell array: variant, ranked QC, visual QC, decision, notes.');
end
home = getenv('HOME');
assert(~isempty(home),'HOME is not defined.');
workdir = fullfile(home,'Documents','MATLAB','ds004837_FESZ_spm');
dataset_root = fullfile(home,'Desktop','ds004837');
addpath(fullfile(home,'Documents','MATLAB','spm'));
spm('defaults','eeg');
spm_jobman('initcfg');
assert(isfolder(workdir),'FESZ work directory not found.');
qc_dir = fullfile(workdir,'QC_Records');
if ~isfolder(qc_dir), mkdir(qc_dir); end
old_dir = pwd;
restore_dir = onCleanup(@() cd(old_dir)); %#ok<NASGU>
cd(workdir);

% Keep an independent result row for each participant, including failures.
blank = struct('Subject',"",'Stage',string(stage),'Status',"Not run", ...
    'Trials',NaN,'DefinedTrials',NaN,'EpochCountDifference',NaN, ...
    'Standard',NaN,'Pitch',NaN,'Duration',NaN, ...
    'Candidates',"",'WatchList',"",'BadChannels',"",'GoodChannels',NaN, ...
    'Threshold',NaN,'Rejected',NaN,'Retained',NaN,'RejectionPct',NaN, ...
    'StandardMaxRatio',NaN,'PitchMaxRatio',NaN,'DurationMaxRatio',NaN, ...
    'Variant',"",'AverageFile',"",'Decision',"",'Error',"");
rows = repmat(blank,numel(subjects),1);
for i = 1:numel(subjects)
    subject = char(subjects(i));
    rows(i).Subject = subjects(i);
    fprintf('\n===== %s | %s (%d/%d) =====\n',stage,subject,i,numel(subjects));
    try
        verify_group(subject,dataset_root);
        switch stage
            case 'prepare'
                P = preprocess_one(subject,workdir,dataset_root);
                rows(i).DefinedTrials = P.defined;
                rows(i).EpochCountDifference = P.excluded;
                rows(i) = screen_one(subject,workdir,rows(i));
            case 'screen'
                rows(i) = screen_one(subject,workdir,rows(i));
            case 'average'
                rows(i) = average_one(subject,workdir,decisions{i},rows(i));
            case 'finalise'
                rows(i) = finalise_one(subject,workdir,decisions(i,:),rows(i));
        end
        rows(i).Status = "Complete";
    catch ME
        rows(i).Status = "Failed";
        rows(i).Error = string(getReport(ME,'extended','hyperlinks','off'));
        fprintf(2,'FAILED %s: %s\n',subject,ME.message);
    end
end
R = struct2table(rows);
% Unique output filename; no replacement of earlier logs.
logfile = [tempname(qc_dir) '_' stage '_batch.csv'];
writetable(R,logfile);
fprintf('\n===== BATCH SUMMARY (%s) =====\n',stage);
if any(strcmp(stage,{'prepare','screen'}))
    disp(R(:,{'Subject','Status','Trials','DefinedTrials','EpochCountDifference', ...
        'Standard','Pitch','Duration','Candidates','WatchList','Error'}));
elseif strcmp(stage,'average')
    disp(R(:,{'Subject','Status','GoodChannels','BadChannels','Threshold', ...
        'Rejected','Retained','Standard','Pitch','Duration', ...
        'StandardMaxRatio','PitchMaxRatio','DurationMaxRatio','Variant','Error'}));
else
    disp(R(:,{'Subject','Status','Decision','Variant','AverageFile','Error'}));
end
fprintf('Complete: %d/%d\n',sum(R.Status=="Complete"),height(R));
fprintf('Batch log: %s\n',logfile);
end

function verify_group(subject,dataset_root)
metadata_file = fullfile(dataset_root,'derivatives','participants.csv');
assert(isfile(metadata_file),'Participant metadata file not found.');
meta = readtable(metadata_file,'TextType','string','VariableNamingRule','preserve');
assert(all(ismember({'RECID','SUBTYPE2'},meta.Properties.VariableNames)), ...
    'Required metadata columns missing.');
participant_id = regexp(subject,'\d+','match','once');
idx = find(strcmp(strtrim(string(meta.RECID)),participant_id));
assert(numel(idx)==1,'Participant missing or duplicated in metadata.');
assert(strcmpi(strtrim(string(meta.SUBTYPE2(idx))),'FESZ'), ...
    'STOP: Participant is not FESZ.');
end

function check_single(D)
assert(strcmp(type(D),'single'),'Expected single-trial data.');
assert(nchannels(D)==102 && all(strcmp(chantype(D),'MEGMAG')), ...
    'Expected 102 magnetometers.');
assert(abs(fsample(D)-200)<1e-6 && nsamples(D)==81,'Unexpected sampling grid.');
t = time(D);
assert(max(abs(t(:)-(-0.1:0.005:0.3)'))<1e-8,'Unexpected epoch time axis.');
assert(isempty(badtrials(D)),'Input contains marked bad trials.');
assert(ntrials(D)>0,'No trials.');
conds = string(conditions(D));
assert(isequal(sort(unique(conds(:))),sort(["Standard";"Pitch Deviant";"Duration Deviant"])), ...
    'Unexpected condition labels.');
end

function check_unused(files)
for k=1:numel(files)
    assert(~isfile(files{k}),'Output already exists: %s',files{k});
    assert(~isfile(strrep(files{k},'.mat','.dat')), ...
        'Output DAT already exists: %s',files{k});
end
end

function [input_file,artefact_file,average_file] = paths_for(subject,workdir,variant)
assert(ismember(string(variant),["original","qc2","qc3"]),'Invalid dataset variant.');
prefix = '';
if ~strcmp(variant,'original'), prefix = [variant '_']; end
stem = [prefix 'flp_fhp_dbe_' subject '_run-01.mat'];
input_file = fullfile(workdir,stem);
artefact_file = fullfile(workdir,['a' stem]);
average_file = fullfile(workdir,['ma' stem]);
end

function P = preprocess_one(subj,workdir,dataset_root)
runname = 'run-01';
actual_group = 'FESZ'; % independently checked in batch dispatcher
rawfile = fullfile(dataset_root, subj, ...
    'ses-0001', 'meg', ...
    [subj '_ses-0001_task-attnmod_' runname '_meg.fif']);

assert(isfile(rawfile), ...
    'Raw FIF file not found. Check participant and run.');

if ~exist(workdir, 'dir')
    mkdir(workdir);
end

continuous_name = ...
    ['spmeeg_' subj '_ses-0001_task-attnmod_' ...
     runname '_meg'];

trialfile = fullfile(workdir, ...
    ['trialdef_' subj '_' runname '.mat']);

epoch_name = ['e_' subj '_' runname];

final_name = ['flp_fhp_db' epoch_name '.mat'];

% Prevent overwriting existing intermediate or final files
expected_files = {
    fullfile(workdir, [continuous_name '.mat'])
    trialfile
    fullfile(workdir, [epoch_name '.mat'])
    fullfile(workdir, ['b' epoch_name '.mat'])
    fullfile(workdir, ['db' epoch_name '.mat'])
    fullfile(workdir, ['fhp_db' epoch_name '.mat'])
    fullfile(workdir, final_name)
};

check_unused(expected_files);

cd(workdir);

fprintf('Starting fixed preprocessing for %s\n', subj);

% =========================================================
% 1. CONVERT RAW FIF -> CONTINUOUS SPM
% =========================================================
disp('STEP 1: Converting raw FIF to SPM');

S = [];
S.dataset = rawfile;
S.outfile = continuous_name;
S.channels = 'MEG';
S.mode = 'continuous';

D_cont = spm_eeg_convert(S);

% =========================================================
% 2. DEFINE TRIALS
% =========================================================
disp('STEP 2: Defining auditory trials');

D = spm_eeg_load( ...
    fullfile(workdir, [continuous_name '.mat']));

ev = events(D);

sel = strcmp({ev.type}, 'STI101_up');

rawvals = {ev(sel).value};
times = [ev(sel).time]';

% Support numeric or text trigger values
vals = nan(numel(rawvals), 1);

for k = 1:numel(rawvals)
    if isnumeric(rawvals{k})
        vals(k) = double(rawvals{k});
    else
        vals(k) = str2double(string(rawvals{k}));
    end
end

trl = [];
conditionlabels = {};

for k = 1:numel(vals)

    if ismember(vals(k), [1 2 3])

        onset_sample = round(times(k) * D.fsample);

        start_sample = onset_sample + ...
            round((-100/1000) * D.fsample);

        end_sample = onset_sample + ...
            round((300/1000) * D.fsample);

        offset = round((-100/1000) * D.fsample);

        trl(end+1, :) = ...
            [start_sample end_sample offset]; %#ok<SAGROW>

        if vals(k) == 1
            conditionlabels{end+1,1} = ...
                'Standard'; %#ok<SAGROW>

        elseif vals(k) == 2
            conditionlabels{end+1,1} = ...
                'Pitch Deviant'; %#ok<SAGROW>

        elseif vals(k) == 3
            conditionlabels{end+1,1} = ...
                'Duration Deviant'; %#ok<SAGROW>
        end
    end
end

assert(~isempty(trl), ...
    'No valid auditory trials were found.');

save(trialfile, 'trl', 'conditionlabels');

fprintf('\nTRIAL DEFINITION SUMMARY\n');
fprintf('Total: %d\n', size(trl,1));
fprintf('Standard: %d\n', ...
    sum(strcmp(conditionlabels, 'Standard')));
fprintf('Pitch Deviant: %d\n', ...
    sum(strcmp(conditionlabels, 'Pitch Deviant')));
fprintf('Duration Deviant: %d\n\n', ...
    sum(strcmp(conditionlabels, 'Duration Deviant')));

% =========================================================
% 3. CONVERT CONTINUOUS -> EPOCHED
% =========================================================
disp('STEP 3: Converting to epoched MEG');

S = [];
S.dataset = fullfile(workdir, ...
    [continuous_name '.mat']);

S.outfile = epoch_name;
S.channels = 'MEG';
S.mode = 'epoched';

% Use saved trial definition file
S.trl = trialfile;
S.conditionlabels = conditionlabels;

D_ep = spm_eeg_convert(S);

% =========================================================
% 4. BASELINE CORRECTION
% =========================================================
disp('STEP 4: Baseline correction (-100 to 0 ms)');

S = [];
S.D = fullfile(workdir, [epoch_name '.mat']);
S.timewin = [-100 0];
S.prefix = 'b';

D_bc = spm_eeg_bc(S);

% =========================================================
% 5. DOWNSAMPLE TO 200 Hz
% =========================================================
disp('STEP 5: Downsampling to 200 Hz');

S = [];
S.D = fullfile(workdir, D_bc.fname);
S.fsample_new = 200;
S.prefix = 'd';

D_ds = spm_eeg_downsample(S);

% =========================================================
% 6. HIGH-PASS FILTER AT 0.5 Hz
% =========================================================
disp('STEP 6: High-pass filtering at 0.5 Hz');

S = [];
S.D = fullfile(workdir, D_ds.fname);

S.band = 'high';
S.freq = 0.5;
S.type = 'butterworth';
S.dir = 'twopass';
S.prefix = 'fhp_';

D_hp = spm_eeg_filter(S);

% =========================================================
% 7. LOW-PASS FILTER AT 20 Hz
% =========================================================
disp('STEP 7: Low-pass filtering at 20 Hz');

S = [];
S.D = fullfile(workdir, D_hp.fname);

S.band = 'low';
S.freq = 20;
S.type = 'butterworth';
S.dir = 'twopass';
S.prefix = 'flp_';

D_lp = spm_eeg_filter(S);

% =========================================================
% FINAL VERIFICATION
% =========================================================
final_file = fullfile(workdir, D_lp.fname);

assert(isfile(final_file), ...
    'Expected final pre-QC file was not created.');

D_final = spm_eeg_load(final_file);

fprintf('\n====================================\n');
fprintf('FIXED PREPROCESSING COMPLETE\n');
fprintf('====================================\n');

fprintf('Participant: %s\n', subj);
fprintf('Verified group: %s\n', actual_group);
fprintf('Sampling rate: %.0f Hz\n', D_final.fsample);

fprintf('\nFinal pre-QC file:\n%s\n', final_file);


check_single(D_final);
assert(isempty(badchannels(D_final)),'Unexpected initial bad channels.');
P.defined = size(trl,1);
P.excluded = P.defined - ntrials(D_final);
assert(P.excluded >= 0,'More epochs than defined trials.');
fprintf('Defined: %d; epoched: %d; difference: %d\n',P.defined,ntrials(D_final),P.excluded);
% Difference is reported, not assumed to be a boundary exclusion without proof.
end

function r = screen_one(subject,workdir,r)
input_file = fullfile(workdir, ...
    ['flp_fhp_dbe_' subject '_run-01.mat']);

assert(isfile(input_file), ...
    'Participant dataset not found.');

D = spm_eeg_load(input_file);
check_single(D);

fprintf('\n====================================\n');
fprintf('AUTOMATED BAD-CHANNEL SCREENING\n');
fprintf('====================================\n');
fprintf('Participant: %s\n',subject);
fprintf('Dataset: %s\n',input_file);
fprintf('Trials in dataset: %d\n',ntrials(D));
fprintf('Channels: %d\n',nchannels(D));
fprintf('====================================\n\n');

%% STEP 2: Verify dataset

labels = chanlabels(D);
conds = conditions(D);

nc = nchannels(D);
nt = ntrials(D);

assert(strcmp(type(D),'single'), ...
    'Expected single-trial data.');

assert(all(strcmp(chantype(D),'MEGMAG')), ...
    'Expected magnetometers only.');

assert(nc == 102, ...
    'Expected 102 magnetometers.');

assert(abs(fsample(D)-200) < 1e-6, ...
    'Expected sampling frequency of 200 Hz.');

assert(nsamples(D) == 81, ...
    'Expected 81 samples per trial.');

assert(isempty(badchannels(D)), ...
    'Dataset already contains marked bad channels.');

assert(isempty(badtrials(D)), ...
    'Dataset already contains marked bad trials.');

%% STEP 3: Screening parameters

z_threshold = 3.5;
persistent_threshold = 50;
watch_threshold = 20;

noisy = false(nc,nt);
quiet = false(nc,nt);

%% STEP 4: Screen every trial

for tr = 1:nt

    X = double(D(:,:,tr));

    assert(all(isfinite(X(:))), ...
        'Non-finite data detected.');

    % Peak-to-peak amplitude for each channel
    p2p = max(X,[],2) - min(X,[],2);

    % Log-transform amplitudes
    metric = log(max(p2p,realmin));

    % Robust centre and spread
    centre = median(metric);

    spread = 1.4826 * median(abs(metric-centre));

    assert(spread > 0, ...
        'Degenerate channel amplitude distribution.');

    % Robust z-score
    z = (metric-centre)./spread;

    % Identify unusually noisy and quiet channels
    noisy(:,tr) = z > z_threshold;
    quiet(:,tr) = z < -z_threshold;

end

%% STEP 5: Calculate condition-specific percentages

condition_names = {'Standard', ...
                   'Pitch Deviant', ...
                   'Duration Deviant'};

noisy_pct = zeros(nc,3);
quiet_pct = zeros(nc,3);

for c = 1:3

    idx = strcmp(conds,condition_names{c});

    assert(any(idx),'Missing experimental condition.');

    noisy_pct(:,c) = 100*mean(noisy(:,idx),2);

    quiet_pct(:,c) = 100*mean(quiet(:,idx),2);

end

% Equal weighting across experimental conditions

mean_noisy = mean(noisy_pct,2);
mean_quiet = mean(quiet_pct,2);

%% STEP 6: Identify persistent abnormal channels

persistent_noisy = ...
    mean_noisy >= persistent_threshold & ...
    sum(noisy_pct >= persistent_threshold,2) >= 2;

persistent_quiet = ...
    mean_quiet >= persistent_threshold & ...
    sum(quiet_pct >= persistent_threshold,2) >= 2;

candidate = persistent_noisy | persistent_quiet;

%% STEP 7: Identify watch-list channels

watchlist = ...
    (any(noisy_pct >= watch_threshold,2) | ...
     any(quiet_pct >= watch_threshold,2)) & ...
     ~candidate;

%% STEP 8: Assign provisional screening status

status = repmat("Retain",nc,1);

status(watchlist) = "Watch-list";

status(candidate) = "Review candidate";

%% STEP 9: Create screening results table

T = table( ...
    string(labels(:)), ...
    noisy_pct(:,1), ...
    noisy_pct(:,2), ...
    noisy_pct(:,3), ...
    mean_noisy, ...
    mean_quiet, ...
    status, ...
    'VariableNames', ...
    {'Channel', ...
     'StandardNoisyPct', ...
     'PitchNoisyPct', ...
     'DurationNoisyPct', ...
     'MeanNoisyPct', ...
     'MeanQuietPct', ...
     'Status'});

% Rank channels by maximum abnormality percentage

T.Priority = max([noisy_pct quiet_pct],[],2);

T = sortrows(T,'Priority','descend');


% Do not silently substitute a stale screening CSV.
qc_dir = fullfile(workdir,'QC_Records');
qc_file = fullfile(qc_dir,[subject '_bad_channel_screening.csv']);
assert(~isfile(qc_file),'Screening record already exists; verify it rather than overwrite.');
writetable(T,qc_file);
fprintf('\nFLAGGED CHANNELS (screening only)\n');
disp(T(T.Status ~= "Retain",:));
r.Trials = nt;
r.Standard = sum(strcmp(conds,'Standard'));
r.Pitch = sum(strcmp(conds,'Pitch Deviant'));
r.Duration = sum(strcmp(conds,'Duration Deviant'));
if any(T.Status=="Review candidate")
    r.Candidates = strjoin(T.Channel(T.Status=="Review candidate"),', ');
end
if any(T.Status=="Watch-list")
    r.WatchList = strjoin(T.Channel(T.Status=="Watch-list"),', ');
end
r.GoodChannels = nc; % no marking performed
fprintf('Screening saved: %s\n',qc_file);
end

function r = average_one(subject,workdir,approved,r)
labels_to_mark = reshape(string(approved),[],1);
assert(all(~ismissing(labels_to_mark)) && all(strlength(labels_to_mark)>0) && ...
    numel(unique(labels_to_mark))==numel(labels_to_mark),'Invalid approved channel list.');
original = paths_for(subject,workdir,'original');
assert(isfile(original),'Original filtered dataset missing.');
D0 = spm_eeg_load(original);
check_single(D0);
assert(isempty(badchannels(D0)), ...
    'Original filtered file already has bad-channel flags; review provenance first.');
T = readtable(fullfile(workdir,'QC_Records',[subject '_bad_channel_screening.csv']), ...
    'TextType','string');
assert(isequal(sort(T.Channel(:)),sort(reshape(string(chanlabels(D0)),[],1))), ...
    'Screening channel labels do not match filtered dataset.');
variant = 'original';
if ~isempty(labels_to_mark), variant = 'qc2'; end
[input_file,artefact_file,average_file] = paths_for(subject,workdir,variant);
check_unused({artefact_file,average_file});
if strcmp(variant,'qc2')
    check_unused({input_file});
    [found,idx] = ismember(labels_to_mark,string(chanlabels(D0)));
    assert(all(found) && numel(idx)<102,'Unknown channel or no good channels remain.');
    S = []; S.D = original; S.outfile = input_file;
    D_copy = spm_eeg_copy(S);
    D_copy = badchannels(D_copy,idx(:)',1);
    save(D_copy);
    D_copy = spm_eeg_load(input_file);
    marked = badchannels(D_copy);
    assert(isequal(sort(marked(:)),sort(idx(:))), ...
        'Unexpected bad-channel flags after copying.');
end
%% STEP 2: Overwrite protection

assert(isfile(input_file), ...
    'Filtered input dataset not found.');

assert(~isfile(artefact_file), ...
    'Artefact-marked MAT file already exists.');

assert(~isfile(strrep(artefact_file,'.mat','.dat')), ...
    'Artefact-marked DAT file already exists.');

assert(~isfile(average_file), ...
    'Averaged MAT file already exists.');

assert(~isfile(strrep(average_file,'.mat','.dat')), ...
    'Averaged DAT file already exists.');

%% STEP 3: Load and verify dataset

D = spm_eeg_load(input_file);
check_single(D);

assert(strcmp(type(D),'single'), ...
    'Expected single-trial data.');

assert(nchannels(D) == 102, ...
    'Expected 102 magnetometers.');

assert(all(strcmp(chantype(D),'MEGMAG')), ...
    'Expected magnetometers only.');

assert(abs(fsample(D)-200) < 1e-6, ...
    'Unexpected sampling frequency.');

assert(nsamples(D) == 81, ...
    'Unexpected number of samples.');

assert(isempty(badtrials(D)), ...
    'Input dataset already contains marked bad trials.');

initial_bad_channels = badchannels(D);

good_idx = setdiff(1:nchannels(D), ...
    initial_bad_channels);

assert(~isempty(good_idx),'No good channels available.');

fprintf('\n====================================\n');
fprintf('PARTICIPANT: %s\n',subject);
fprintf('Total trials: %d\n',ntrials(D));
fprintf('Good channels: %d\n',numel(good_idx));
fprintf('Bad channels: %d\n', ...
    numel(initial_bad_channels));
fprintf('====================================\n');

%% STEP 4: Calculate artefact threshold

trial_peak = zeros(ntrials(D),1);

for tr = 1:ntrials(D)

    X = double(D(good_idx,:,tr));

    assert(all(isfinite(X(:))), ...
        'Non-finite data detected.');

    trial_peak(tr) = max(abs(X(:)));

end

threshold = prctile(trial_peak,97.5);

assert(isfinite(threshold) && threshold > 0, ...
    'Invalid artefact threshold.');

expected_bad = find(trial_peak > threshold);

fprintf('\nARTEFACT THRESHOLD CALIBRATION\n');
fprintf('Threshold: %.2f\n',threshold);
fprintf('Expected rejected trials: %d\n', ...
    numel(expected_bad));
fprintf('Expected rejection rate: %.2f%%\n', ...
    100*numel(expected_bad)/ntrials(D));

%% STEP 5: Artefact rejection

fprintf('\nRUNNING ARTEFACT REJECTION\n');

S = [];

S.D = input_file;
S.mode = 'reject';
S.badchanthresh = 0.2;
S.append = true;
S.prefix = 'a';

S.methods(1).channels = {'MEG'};
S.methods(1).fun = 'threshchan';
S.methods(1).settings.threshold = threshold;
S.methods(1).settings.excwin = 400;

D_art = spm_eeg_artefact(S);

%% STEP 6: Verify artefact rejection

D_art = spm_eeg_load(artefact_file);

bad_idx = badtrials(D_art);

good_trial_idx = setdiff(1:ntrials(D_art), ...
    bad_idx);

rejection_pct = ...
    100*numel(bad_idx)/ntrials(D_art);

fprintf('\nARTEFACT REJECTION RESULTS\n');
fprintf('Participant: %s\n',subject);
fprintf('Threshold: %.2f\n',threshold);
fprintf('Total trials: %d\n',ntrials(D_art));
fprintf('Rejected trials: %d\n',numel(bad_idx));
fprintf('Retained trials: %d\n', ...
    numel(good_trial_idx));
fprintf('Rejection rate: %.2f%%\n',rejection_pct);

fprintf('Bad channels after rejection: %d\n', ...
    numel(badchannels(D_art)));

if ~isempty(badchannels(D_art))
    disp(chanlabels(D_art,badchannels(D_art)));
end

%% STEP 7: Condition-specific trial counts

conds = conditions(D_art);

condition_names = {'Standard', ...
                   'Pitch Deviant', ...
                   'Duration Deviant'};

condition_total = zeros(3,1);
condition_bad = zeros(3,1);
condition_good = zeros(3,1);

fprintf('\nCONDITION-WISE TRIAL COUNTS\n');

for c = 1:3

    idx = find(strcmp(conds,condition_names{c}));

    condition_total(c) = numel(idx);

    condition_bad(c) = ...
        numel(intersect(idx,bad_idx));

    condition_good(c) = ...
        numel(intersect(idx,good_trial_idx));

    fprintf('%s: Total = %d | Bad = %d | Good = %d\n', ...
        condition_names{c}, ...
        condition_total(c), ...
        condition_bad(c), ...
        condition_good(c));

end

%% STEP 8: Safety checks before averaging

assert(ntrials(D_art) == ntrials(D), ...
    'Unexpected change in total trial count.');

assert(isequal(sort(badchannels(D_art)), ...
    sort(initial_bad_channels)), ...
    'Bad-channel list changed. Review before averaging.');

assert(isequal(sort(bad_idx(:)), ...
    sort(expected_bad(:))), ...
    'Actual rejected trials differ from predicted trials.');

assert(all(condition_good > 0), ...
    'At least one condition has no retained trials.');

%% STEP 9: Robust averaging

fprintf('\nRUNNING ROBUST AVERAGING\n');

S = [];

S.D = artefact_file;

S.robust = [];
S.robust.ks = 3;
S.robust.bycondition = 1;
S.robust.savew = 1;

S.removebad = 1;
S.plv = 0;
S.prefix = 'm';

D_avg = spm_eeg_average(S);

%% STEP 10: Verify averaged dataset

D_avg = spm_eeg_load(average_file);

assert(strcmp(type(D_avg),'evoked'), ...
    'Expected evoked dataset.');

assert(nchannels(D_avg) == 102, ...
    'Unexpected channel count.');

assert(ntrials(D_avg) == 3, ...
    'Expected three averaged conditions.');

assert(nsamples(D_avg) == 81, ...
    'Unexpected sample count.');

assert(abs(fsample(D_avg)-200) < 1e-6, ...
    'Unexpected sampling frequency.');

assert(isequal(sort(reshape(string(conditions(D_avg)),[],1)), ...
    sort(reshape(string(condition_names),[],1))), ...
    'Unexpected averaged condition labels.');

assert(isequal(sort(badchannels(D_avg)),sort(initial_bad_channels)), ...
    'Averaged bad-channel flags changed.');

fprintf('\nROBUST AVERAGING VERIFICATION\n');
fprintf('Channels: %d\n',nchannels(D_avg));
fprintf('Conditions: %d\n',ntrials(D_avg));
fprintf('Samples: %d\n',nsamples(D_avg));
fprintf('Sampling rate: %.0f Hz\n',fsample(D_avg));
fprintf('Bad channels: %d\n', ...
    numel(badchannels(D_avg)));

fprintf('\nCondition order:\n');
disp(conditions(D_avg));

%% STEP 11: Ranked-channel QC

labels = chanlabels(D_avg);
conds_avg = conditions(D_avg);

avg_good_idx = setdiff(1:nchannels(D_avg), ...
    badchannels(D_avg));

fprintf('\nPOST-AVERAGE RANKED-CHANNEL QC\n');

for c = 1:ntrials(D_avg)

    X = double(D_avg(avg_good_idx,:,c));

    assert(all(isfinite(X(:))), ...
        'Non-finite averaged data detected.');

    peak = max(abs(X),[],2);

    median_peak = median(peak);

    assert(median_peak > 0, ...
        'Zero median channel amplitude.');

    [sorted_peak,idx] = sort(peak,'descend');

    fprintf('\n%s\n',conds_avg{c});

    fprintf('Median channel peak: %.2f\n', ...
        median_peak);

    for k = 1:min(10,numel(idx))

        channel_idx = avg_good_idx(idx(k));

        fprintf(['%2d. %s | Peak: %.2f | ' ...
            'Ratio to median: %.2f\n'], ...
            k,labels{channel_idx},sorted_peak(k), ...
            sorted_peak(k)/median_peak);

    end

end

%% STEP 12: Final summary

fprintf('\n====================================\n');
fprintf('ARTEFACT REJECTION AND AVERAGING COMPLETE\n');
fprintf('====================================\n');

fprintf('Participant: %s\n',subject);
fprintf('Artefact threshold: %.2f\n',threshold);
fprintf('Rejected trials: %d\n',numel(bad_idx));
fprintf('Retained trials: %d\n',numel(good_trial_idx));
fprintf('Rejection rate: %.2f%%\n',rejection_pct);
fprintf('Bad channels: %d\n', ...
    numel(badchannels(D_avg)));

fprintf('\nFinal averaged file:\n%s\n',average_file);

fprintf('====================================\n');

r.Trials = ntrials(D_art);
if ~isempty(badchannels(D_avg))
    r.BadChannels = strjoin(string(chanlabels(D_avg,badchannels(D_avg))),', ');
end
r.GoodChannels = numel(avg_good_idx);
r.Threshold = threshold;
r.Rejected = numel(bad_idx);
r.Retained = numel(good_trial_idx);
r.RejectionPct = rejection_pct;
r.Standard = condition_good(1);
r.Pitch = condition_good(2);
r.Duration = condition_good(3);
for c=1:ntrials(D_avg)
    X = double(D_avg(avg_good_idx,:,c));
    peaks = max(abs(X),[],2);
    ratio = max(peaks)/median(peaks);
    switch conds_avg{c}
        case 'Standard', r.StandardMaxRatio = ratio;
        case 'Pitch Deviant', r.PitchMaxRatio = ratio;
        case 'Duration Deviant', r.DurationMaxRatio = ratio;
    end
end
r.Variant = string(variant);
r.AverageFile = string(average_file);
end

function r = finalise_one(subject,workdir,decisions,r)
variant = char(string(decisions{1}));
[input_file,artefact_file,average_file] = paths_for(subject,workdir,variant);
qc_dir = fullfile(workdir,'QC_Records');
screening_file = fullfile(qc_dir, ...
    [subject '_bad_channel_screening.csv']);

qc_file = fullfile(qc_dir, ...
    [subject '_final_QC.mat']);

%% STEP 2: Verify required files

assert(isfile(input_file),'Filtered dataset missing.');
assert(isfile(artefact_file),'Artefact dataset missing.');
assert(isfile(average_file),'Averaged dataset missing.');
assert(isfile(screening_file),'Screening record missing.');

assert(~isfile(qc_file), ...
    'Final QC record already exists.');

%% STEP 3: Load participant datasets

D = spm_eeg_load(input_file);
check_single(D);
D_art = spm_eeg_load(artefact_file);
D_avg = spm_eeg_load(average_file);

T = readtable(screening_file,'TextType','string');

assert(isequal(sort(badchannels(D)),sort(badchannels(D_art))) && ...
    isequal(sort(badchannels(D_art)),sort(badchannels(D_avg))), ...
    'Bad-channel flags differ across datasets.');
assert(nchannels(D_avg)==102 && nsamples(D_avg)==81 && abs(fsample(D_avg)-200)<1e-6, ...
    'Unexpected average dimensions.');
assert(isequal(sort(reshape(string(conditions(D_avg)),[],1)), ...
    sort(["Standard";"Pitch Deviant";"Duration Deviant"])), ...
    'Unexpected average conditions.');
assert(ntrials(D) == ntrials(D_art), ...
    'Trial counts do not match.');

assert(strcmp(type(D_avg),'evoked'), ...
    'Expected evoked dataset.');

assert(ntrials(D_avg) == 3, ...
    'Expected three averaged conditions.');

assert(height(T) == nchannels(D), ...
    'Screening channel count does not match.');

%% STEP 4: Recover artefact threshold

initial_good_idx = setdiff(1:nchannels(D), ...
    badchannels(D));

trial_peak = zeros(ntrials(D),1);

for tr = 1:ntrials(D)

    X = double(D(initial_good_idx,:,tr));

    assert(all(isfinite(X(:))), ...
        'Non-finite data detected.');

    trial_peak(tr) = max(abs(X(:)));

end

threshold = prctile(trial_peak,97.5);

bad_idx = badtrials(D_art);

good_idx = setdiff(1:ntrials(D_art),bad_idx);

expected_bad = find(trial_peak > threshold);

assert(isequal(sort(bad_idx(:)), ...
    sort(expected_bad(:))), ...
    'Rejected trials differ from calibrated threshold.');

%% STEP 5: Construct QC record

QC = struct;

QC.subject = subject;
QC.group = 'FESZ';
QC.date = datestr(now,'yyyy-mm-dd');

QC.total_trials = ntrials(D_art);

QC.bad_channels = {};

if ~isempty(badchannels(D_avg))

    QC.bad_channels = chanlabels( ...
        D_avg,badchannels(D_avg));

end

QC.good_channels = nchannels(D_avg) - ...
    numel(badchannels(D_avg));

QC.automated_candidates = ...
    sum(T.Status == "Review candidate");

QC.watchlist_channels = ...
    sum(T.Status == "Watch-list");

QC.watchlist_labels = ...
    T.Channel(T.Status == "Watch-list");

QC.artefact_threshold = threshold;
QC.rejected_trials = numel(bad_idx);
QC.retained_trials = numel(good_idx);

QC.rejection_pct = ...
    100*numel(bad_idx)/ntrials(D_art);

QC.rejected_trial_indices = bad_idx;

%% STEP 6: Condition-specific counts

conds = conditions(D_art);

QC.standard_retained = ...
    sum(strcmp(conds(good_idx),'Standard'));

QC.pitch_retained = ...
    sum(strcmp(conds(good_idx),'Pitch Deviant'));

QC.duration_retained = ...
    sum(strcmp(conds(good_idx),'Duration Deviant'));

assert(QC.standard_retained + ...
       QC.pitch_retained + ...
       QC.duration_retained == QC.retained_trials, ...
       'Condition counts do not match retained trials.');

QC.robust_averaging = true;
QC.condition_order = conditions(D_avg);

%% STEP 7: Calculate post-average QC metrics

avg_good_idx = setdiff(1:nchannels(D_avg), ...
    badchannels(D_avg));

labels = chanlabels(D_avg);

for c = 1:ntrials(D_avg)

    X = double(D_avg(avg_good_idx,:,c));

    assert(all(isfinite(X(:))), ...
        'Non-finite averaged data detected.');

    peak = max(abs(X),[],2);

    [max_peak,k] = max(peak);

    median_peak = median(peak);

    assert(median_peak > 0, ...
        'Invalid median channel peak.');

    QC.average_QC(c).condition = ...
        QC.condition_order{c};

    QC.average_QC(c).median_peak = median_peak;

    QC.average_QC(c).maximum_peak = max_peak;

    QC.average_QC(c).maximum_channel = ...
        labels{avg_good_idx(k)};

    QC.average_QC(c).maximum_ratio = ...
        max_peak/median_peak;

end


QC.ranked_channel_QC = strtrim(char(string(decisions{2})));
QC.visual_QC = strtrim(char(string(decisions{3})));
QC.decision = validatestring(char(string(decisions{4})), ...
    {'Retain','Borderline','Exclude','Pending'});
QC.notes = char(string(decisions{5}));
assert(~isempty(QC.ranked_channel_QC) && ~isempty(QC.visual_QC) && ...
    ~strcmpi(QC.visual_QC,'My assessment'),'Enter actual QC assessments, not placeholders.');
QC.input_file = input_file;
QC.artefact_file = artefact_file;
QC.average_file = average_file;
QC.preprocessing_revision = find(strcmp(variant,{'original','qc2','qc3'}));
QC.remaining_watchlist_labels = setdiff(QC.watchlist_labels,string(QC.bad_channels));
QC.post_average_lowpass_applied = false;
save(qc_file,'QC');
assert(isfile(qc_file),'QC record not saved.');
r.Decision = string(QC.decision);
r.Variant = string(variant);
r.AverageFile = string(average_file);
r.Retained = QC.retained_trials;
r.Rejected = QC.rejected_trials;
r.GoodChannels = QC.good_channels;
fprintf('QC saved: %s\n',qc_file);
end
