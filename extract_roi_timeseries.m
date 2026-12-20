function extract_roi_timeseries(k)
% EXTRACT_ROI_TIMESERIES  Extract ROI time series from 4D fMRI NIfTI images.
%
%   extract_roi_timeseries        - process every subject in the subject list
%   extract_roi_timeseries(k)     - process only row k of the subject list
%                                   (handy for cluster job arrays)
%
% All settings are in the USER SETTINGS block below. No config file is needed.
%
% Supports, in the same ROI list and per ROI file:
%   * NIfTI mask ROIs  (.nii, .nii.gz, .img)  -> every non-zero voxel is in the ROI
%   * MarsBaR ROIs     (*_roi.mat)
%
% Requirements: MATLAB, SPM (8/12) and the MarsBaR toolbox.
%
% Input files
%   Subject list : CSV with a header row. The FIRST THREE columns must be
%                  subject ID, visit, session (column names do not matter).
%   ROI list     : text file, one ROI file path per line (blank lines and
%                  lines starting with '#' are ignored; relative paths are
%                  resolved against the folder of the list file).
%
% Output (one file per subject/visit/session):
%   <outputDir>/<outputPrefix>_<extractValue>_ts_<subject>_<visit>_<session>.mat
%   containing the struct roi_data with fields
%       timeseries : n_ROIs x n_timepoints
%       roi_names  : 1 x n_ROIs cell array of ROI file paths
%
% Adapted from the Menon lab SCSNL extraction scripts (W. Cai).

%% ============================ USER SETTINGS ============================
S = struct();

% --- Toolboxes: leave '' if SPM and MarsBaR are already on the MATLAB path
S.spmPath     = '';     % e.g. '/home/me/software/spm12'
S.marsbarPath = '';     % e.g. '/home/me/software/marsbar-0.44'

% --- Subject list (CSV: subject, visit, session; header in row 1)
S.subjectListFile = '/path/to/subjectlist.csv';
S.subjectPadWidth = 0;  % left-pad subject IDs with zeros to this width (0 = no padding)

% --- ROI list (text file, one ROI path per line)
S.roiListFile = '/path/to/roilist.txt';

% --- Location of the functional image for each subject.
%     Edit this function handle to match YOUR folder structure. It receives the
%     subject, visit and session as strings and must return the path of a 4D
%     NIfTI file. A '.gz' version is used automatically if only that exists.
S.imageFile = @(subject, visit, session) fullfile('/path/to/data', subject, ...
    ['visit' visit], ['session' session], 'fmri', 'rest', 'swar', 'swarI.nii');

% --- What to extract: 'mean', 'median', 'eigen1', 'wtmean', 'min', 'max'
S.extractValue = 'eigen1';

% --- Output
S.outputDir    = '/path/to/output/';
S.outputPrefix = 'swarI';   % first part of the output file name
S.overwrite    = true;      % false = skip subjects whose output already exists
%% =======================================================================

setup_toolboxes(S);

subj     = read_subject_list(S.subjectListFile, S.subjectPadWidth);
roiFiles = read_roi_list(S.roiListFile);
nSubj    = numel(subj.id);

if nargin < 1 || isempty(k)
    idx = 1:nSubj;
else
    if any(k < 1 | k > nSubj | k ~= round(k))
        error('k must be between 1 and %d (rows in the subject list).', nSubj);
    end
    idx = k;
end

if exist(S.outputDir, 'dir') ~= 7
    mkdir(S.outputDir);
end

nOk = 0; nSkip = 0; nFail = 0;
for ii = idx
    subject = subj.id{ii};
    visit   = subj.visit{ii};
    session = subj.session{ii};

    outFile = fullfile(S.outputDir, sprintf('%s_%s_ts_%s_%s_%s.mat', ...
        S.outputPrefix, S.extractValue, subject, visit, session));
    if ~S.overwrite && exist(outFile, 'file') == 2
        fprintf('[%d] %s: output exists, skipping.\n', ii, subject);
        nSkip = nSkip + 1;
        continue;
    end

    fprintf('[%d] extracting data from subject %s (visit %s, session %s)\n', ...
        ii, subject, visit, session);
    try
        roi_data = extract_one(S, subject, visit, session, roiFiles);
        save(outFile, 'roi_data');
        nOk = nOk + 1;
    catch ME
        if isscalar(idx)
            rethrow(ME);
        end
        fprintf(2, '   FAILED: %s\n', ME.message);
        nFail = nFail + 1;
    end
end

fprintf('\nDone: %d saved, %d skipped, %d failed.\n', nOk, nSkip, nFail);
end


%% ======================================================================
%  Local functions
%  ======================================================================
function roi_data = extract_one(S, subject, visit, session, roiFiles)
tmpDir = tempname;                       % for temporary un-gzipped copies
mkdir(tmpDir);
cleaner = onCleanup(@() remove_dir(tmpDir)); %#ok<NASGU>

imgFile = resolve_nifti(S.imageFile(subject, visit, session), tmpDir);

nRoi = numel(roiFiles);
timeseries = [];
for r = 1:nRoi
    fprintf('   ROI %d/%d: %s\n', r, nRoi, roiFiles{r});
    roiObj = load_roi(roiFiles{r}, tmpDir);
    y = get_marsy(roiObj, imgFile, S.extractValue);
    x = summary_data(y);
    if isempty(timeseries)
        timeseries = nan(nRoi, numel(x));
    end
    timeseries(r, :) = x(:)';
end

roi_data.timeseries = timeseries;
roi_data.roi_names  = roiFiles(:)';
end


function obj = load_roi(roiFile, tmpDir)
lname = lower(roiFile);
if endsWith(lname, {'.nii', '.nii.gz', '.img'})
    f   = resolve_nifti(roiFile, tmpDir);
    vol = spm_vol(f);
    obj = maroi_image(struct('vol', vol, 'binarize', 1));
elseif endsWith(lname, '.mat')
    objs = maroi('load_cell', roiFile);
    if numel(objs) > 1
        warning('%s contains %d ROIs; only the first is used.', roiFile, numel(objs));
    end
    obj = objs{1};
else
    error('Unsupported ROI file type: %s', roiFile);
end
end


function p = resolve_nifti(p, tmpDir)
% Return a path SPM can read. If only a .gz exists, unzip it into tmpDir
% (the original data are never modified).
if endsWith(p, '.gz')
    gz = p;
else
    if exist(p, 'file') == 2, return; end
    gz = [p '.gz'];
end
if exist(gz, 'file') ~= 2
    error('File not found: %s', p);
end
files = gunzip(gz, tmpDir);
p = files{1};
end


function remove_dir(d)
try
    if exist(d, 'dir') == 7, rmdir(d, 's'); end
catch
end
end


function setup_toolboxes(S)
if ~isempty(S.spmPath),     addpath(S.spmPath);          end
if ~isempty(S.marsbarPath), addpath(genpath(S.marsbarPath)); end
if isempty(which('spm_vol'))
    error('SPM not found. Set S.spmPath or add SPM to the MATLAB path.');
end
if isempty(which('get_marsy'))
    error('MarsBaR not found. Set S.marsbarPath or add MarsBaR to the MATLAB path.');
end
end


function subj = read_subject_list(file, padWidth)
% First three columns = subject, visit, session, all read as text so that
% leading zeros are preserved.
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


function roiFiles = read_roi_list(listFile)
lines = strtrim(strsplit(fileread(listFile), {'\r\n', '\n', '\r'}));
lines = lines(~cellfun(@isempty, lines) & ~startsWith(lines, '#'));
listDir = fileparts(listFile);
roiFiles = lines;
for i = 1:numel(lines)
    p = lines{i};
    if exist(p, 'file') ~= 2 && exist(fullfile(listDir, p), 'file') == 2
        roiFiles{i} = fullfile(listDir, p);
    end
end
if isempty(roiFiles)
    error('No ROI files found in %s', listFile);
end
end
