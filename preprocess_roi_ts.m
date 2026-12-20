function preprocess_roi_ts()
% PREPROCESS_ROI_TS  Collect filtered ROI time series of all subjects into one file.
%
% For every subject: select ROIs, linearly detrend, z-score each ROI time series.
%
% Reads  <tsDir>/<inputPrefix>_<subject>_<visit>_<session>.mat  (struct roi_data)
% Saves  one .mat file (S.outputFile) with
%     data      : 1 x N cell array, each cell n_ROIs x n_timepoints
%     roi_names : 1 x n_ROIs cell array
%     subjects  : N x 3 cell array {subject, visit, session}, same order as data
%
% Requirements: base MATLAB only.

%% ============================ USER SETTINGS ============================
S = struct();

S.subjectListFile = '/path/to/subjectlist.csv';  % first 3 columns: subject, visit, session (header in row 1)
S.subjectPadWidth = 0;                           % zero-pad subject IDs to this width (0 = none)

S.tsDir       = '/path/to/time_series_folder/';
S.inputPrefix = 'hp_regmov_swarI_eigen1_ts_dt1'; % input name without _<subject>_<visit>_<session>.mat

S.roiIdx   = [];   % ROIs to keep, e.g. [1:11] or [9 11 12]; [] = all ROIs
S.roiNames = {};   % names of the kept ROIs (same length as roiIdx);
                   % {} = derived from the ROI file names stored in the data

S.outputFile = '/path/to/output/roi_ts_dataset.mat';

S.onMissing = 'error';   % 'error' = stop if a subject file is missing; 'skip' = warn and continue
%% =======================================================================

subj = read_subject_list(S.subjectListFile, S.subjectPadWidth);
nSubj = numel(subj.id);

data = {};
kept = {};
roi_names = S.roiNames;

for i = 1:nSubj
    subject = subj.id{i};
    fprintf('subject: %s\n', subject);
    fname = fullfile(S.tsDir, sprintf('%s_%s_%s_%s.mat', S.inputPrefix, ...
        subject, subj.visit{i}, subj.session{i}));

    if exist(fname, 'file') ~= 2
        if strcmp(S.onMissing, 'skip')
            warning('Missing file, subject skipped: %s', fname);
            continue;
        else
            error('Missing file: %s', fname);
        end
    end

    m = load(fname, 'roi_data');
    X = m.roi_data.timeseries;

    if isempty(S.roiIdx), idx = 1:size(X, 1); else, idx = S.roiIdx; end
    if any(idx > size(X, 1))
        error('ROI index out of range for %s (file has %d ROIs).', fname, size(X, 1));
    end

    if isempty(roi_names)                       % derive names from the first file
        if isfield(m.roi_data, 'roi_names') && numel(m.roi_data.roi_names) >= max(idx)
            roi_names = cell(1, numel(idx));
            for j = 1:numel(idx)
                [~, n] = fileparts(m.roi_data.roi_names{idx(j)});
                roi_names{j} = regexprep(n, '\.nii$', '');
            end
        else
            roi_names = arrayfun(@(j) sprintf('ROI%d', j), idx, 'UniformOutput', false);
        end
    end
    if numel(roi_names) ~= numel(idx)
        error('S.roiNames has %d entries but %d ROIs are selected.', numel(roi_names), numel(idx));
    end

    X = X(idx, :);
    for r = 1:size(X, 1)
        x = detrend(X(r, :));                  % remove linear trend
        X(r, :) = (x - mean(x)) / std(x);      % z-score
    end

    data{end+1} = X;                           %#ok<AGROW>
    kept(end+1, :) = {subject, subj.visit{i}, subj.session{i}}; %#ok<AGROW>
end

outDir = fileparts(S.outputFile);
if ~isempty(outDir) && exist(outDir, 'dir') ~= 7
    mkdir(outDir);
end
subjects = kept; %#ok<NASGU>
save(S.outputFile, 'data', 'roi_names', 'subjects');
fprintf('\nSaved %d of %d subjects (%d ROIs) to %s\n', numel(data), nSubj, numel(roi_names), S.outputFile);
end


%% ======================================================================
function subj = read_subject_list(file, padWidth)
opts = detectImportOptions(file);
if numel(opts.VariableNames) < 3
    error('Subject list needs at least 3 columns: subject, visit, session.');
end
opts.SelectedVariableNames = opts.VariableNames(1:3);
opts = setvartype(opts, opts.SelectedVariableNames, 'char');
T = readtable(file, opts);
subj.id      = strtrim(T{:, 1});
subj.visit   = strtrim(T{:, 2});
subj.session = strtrim(T{:, 3});
if padWidth > 0
    subj.id = cellfun(@(s) [repmat('0', 1, max(0, padWidth - numel(s))) s], ...
        subj.id, 'UniformOutput', false);
end
end
