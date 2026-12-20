function hp_filter_roi_ts()
% HP_FILTER_ROI_TS  Temporal filtering (FIR + zero-phase filtfilt) of ROI time series.
%
% Reads  <tsDir>/<inputPrefix>_<subject>_<visit>_<session>.mat   (struct roi_data,
%        field timeseries = n_ROIs x n_timepoints, e.g. from extract_roi_timeseries
%        followed by motion regression)
% Writes <tsDir>/<outputPrefix><inputPrefix>_<subject>_<visit>_<session>.mat
%
% Filter type is set by the cutoffs (in Hz):
%   fl > 0, fh = 0  -> high-pass at fl
%   fl = 0, fh > 0  -> low-pass at fh
%   both > 0        -> band-pass [fl fh]
%
% Requirements: MATLAB Signal Processing Toolbox (fir1, filtfilt).

%% ============================ USER SETTINGS ============================
S = struct();

S.subjectListFile = '/path/to/subjectlist.csv';  % first 3 columns: subject, visit, session (header in row 1)
S.subjectPadWidth = 0;                           % zero-pad subject IDs to this width (0 = none)

S.tsDir       = '/path/to/time_series_folder/';
S.inputPrefix = 'regmov_swarI_eigen1_ts_dt1';    % input name without _<subject>_<visit>_<session>.mat
S.outputPrefix = 'hp_';                          % prepended to the input file name

S.TR = [];          % repetition time in SECONDS -- REQUIRED, e.g. 2 or 0.8
S.fl = 0.008;       % high-pass cutoff in Hz (0 = off)
S.fh = 0;           % low-pass cutoff in Hz  (0 = off)

S.filterOrder = []; % [] = automatic: 3 cycles of the cutoff period (reduced for short scans)
%% =======================================================================

if isempty(S.TR)
    error('Set S.TR (repetition time in seconds).');
end
if isempty(which('fir1')) || isempty(which('filtfilt'))
    error('fir1/filtfilt not found: the Signal Processing Toolbox is required.');
end

Fs  = 1 / S.TR;
nyq = Fs / 2;
if S.fl <= 0 && S.fh <= 0
    error('Both cutoffs are 0: nothing to filter.');
end
if S.fl > 0 && S.fh > 0 && S.fl >= S.fh
    error('S.fl must be smaller than S.fh for a band-pass filter.');
end
if max(S.fl, S.fh) >= nyq
    error('Cutoff (%.4g Hz) must be below the Nyquist frequency (%.4g Hz).', max(S.fl, S.fh), nyq);
end

cutoff = S.fl;
if cutoff <= 0, cutoff = S.fh; end
if isempty(S.filterOrder)
    orderDefault = 3 * fix(Fs / cutoff);
else
    orderDefault = S.filterOrder;
end
orderDefault = 2 * floor(orderDefault / 2);      % FIR order must be even

subj = read_subject_list(S.subjectListFile, S.subjectPadWidth);
nSubj = numel(subj.id);

fprintf('Time series folder: %s\n', S.tsDir);
fprintf('Input prefix      : %s\n', S.inputPrefix);
fprintf('TR = %.3f s (Fs = %.3f Hz, Nyquist = %.3f Hz), fl = %.4g, fh = %.4g\n\n', ...
    S.TR, Fs, nyq, S.fl, S.fh);

nOk = 0; nMissing = 0; nFail = 0;
for i = 1:nSubj
    subject = subj.id{i};
    name = sprintf('%s_%s_%s_%s.mat', S.inputPrefix, subject, subj.visit{i}, subj.session{i});
    inFile  = fullfile(S.tsDir, name);
    outFile = fullfile(S.tsDir, [S.outputPrefix name]);

    if exist(inFile, 'file') ~= 2
        fprintf('%s does not exist\n', inFile);
        nMissing = nMissing + 1;
        continue;
    end
    fprintf('---> %d: %s\n', i, subject);

    try
        d = load(inFile, 'roi_data');
        roi_data = d.roi_data;
        ts = roi_data.timeseries';                % frames x ROIs
        nframes = size(ts, 1);

        % order must be even and < nframes/3 for filtfilt
        N = min(orderDefault, 2 * floor((nframes - 1) / 6));
        if N < 2
            error('Only %d frames: too short to filter.', nframes);
        end
        if N < orderDefault
            fprintf('     note: only %d frames, filter order reduced from %d to %d\n', ...
                nframes, orderDefault, N);
        end

        B = make_fir(N, S.fl, S.fh, nyq);
        roi_data.timeseries = filtfilt(B, 1, ts)';

        save(outFile, 'roi_data');
        nOk = nOk + 1;
    catch ME
        fprintf(2, 'FAILED subject %s: %s\n', subject, ME.message);
        nFail = nFail + 1;
    end
end

fprintf('\nDone: %d saved, %d missing input, %d failed (of %d rows).\n', nOk, nMissing, nFail, nSubj);
end


%% ======================================================================
function B = make_fir(N, fl, fh, nyq)
% Hamming-windowed FIR (fir1). Replaces the lab-specific getFiltCoeffs.
if fl > 0 && fh > 0
    B = fir1(N, [fl fh] / nyq, 'bandpass');
elseif fl > 0
    B = fir1(N, fl / nyq, 'high');
else
    B = fir1(N, fh / nyq, 'low');
end
end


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
