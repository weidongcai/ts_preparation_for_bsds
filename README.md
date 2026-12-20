# ROI Time Series Processing Pipeline (MATLAB)

Scripts for extracting ROI time series from preprocessed fMRI data and preparing them for analysis (e.g., functional connectivity). Adapted from the Menon lab (Stanford SCSNL) scripts originally written by Weidong Cai, and generalized so they can run in any lab's computing environment.

## Pipeline overview

```
 preprocessed 4D fMRI (.nii)  +  ROI files (.nii / .mat)
                    |
        1. extract_roi_timeseries.m
                    |        swarI_eigen1_ts_<subject>_<visit>_<session>.mat
                    v
        2. motion regression  (NOT INCLUDED -- see note below)
                    |        regmov_swarI_eigen1_ts_dt1_<subject>_<visit>_<session>.mat
                    v
        3. hp_filter_roi_ts.m
                    |        hp_regmov_swarI_eigen1_ts_dt1_<subject>_<visit>_<session>.mat
                    v
        4. preprocess_roi_ts.m
                             one .mat file: detrended, z-scored data for all subjects
```

| Step | Script | What it does |
|------|--------|--------------|
| 1 | `extract_roi_timeseries.m` | Extracts one time series per ROI (mean, median, first eigenvariate, ...) from each subject's 4D NIfTI image |
| 2 | *motion regression* | Regresses head-motion parameters out of the time series. **Not part of this package**; use your own implementation or the lab's `regressTs_movment.m` |
| 3 | `hp_filter_roi_ts.m` | FIR filtering (high-pass, low-pass or band-pass) with zero-phase `filtfilt` |
| 4 | `preprocess_roi_ts.m` | Selects ROIs, linearly detrends, z-scores, and collects all subjects into one file |

Each script is a standalone MATLAB function. **All settings are in a `USER SETTINGS` block at the top of each script; edit that block, save, and run.** No config files are used.

If you skip step 2, simply point the `inputPrefix` of the following steps at whatever your previous step produced (see "Chaining the steps").

## Requirements

- MATLAB R2017b or newer (uses `detectImportOptions`, `endsWith`, `gunzip`)
- Step 1: [SPM](https://www.fil.ion.ucl.ac.uk/spm/) (SPM8 or SPM12) and the [MarsBaR](https://marsbar-toolbox.github.io/) toolbox
- Step 3: Signal Processing Toolbox (`fir1`, `filtfilt`)
- Step 4: base MATLAB only

## Input files

### 1. Subject list (CSV)

A CSV with a **header row**. The **first three columns** must be subject ID, visit and session (column names don't matter; extra columns are ignored):

```
pid,visit,session
0101,1,1
0102,1,1
0102,2,1
```

IDs are read as text, so leading zeros are preserved. If your IDs need zero-padding, set `S.subjectPadWidth` (e.g. `4` turns `12` into `0012`). If you have no visits or sessions, use a constant such as `1`.

### 2. ROI list (text file)

One ROI file path per line. Blank lines and lines starting with `#` are ignored. Relative paths are resolved relative to the folder containing the list.

```
/data/rois/lAI.nii
/data/rois/rAI.nii
/data/rois/PCC_roi.mat
```

Supported ROI formats (can be mixed in one list):

- **NIfTI masks** (`.nii`, `.nii.gz`, `.img`): every non-zero voxel is treated as inside the ROI
- **MarsBaR ROIs** (`*_roi.mat`): the first ROI in the file is used

The order of the ROIs in this list is the row order of the output time series.

### 3. Functional images

4D NIfTI files (`.nii`, or `.nii.gz`). The location is defined by a function handle in step 1 (see below), so any folder layout works.

## Step-by-step usage

### Step 1: Extract time series

Open `extract_roi_timeseries.m` and edit the `USER SETTINGS` block:

| Setting | Meaning |
|---------|---------|
| `S.spmPath`, `S.marsbarPath` | Folders of SPM and MarsBaR. Leave `''` if already on your MATLAB path |
| `S.subjectListFile` | Subject list CSV |
| `S.subjectPadWidth` | Zero-pad subject IDs to this width (`0` = off) |
| `S.roiListFile` | ROI list text file |
| `S.imageFile` | Function handle returning the 4D image path for a subject (see below) |
| `S.extractValue` | `'mean'`, `'median'`, `'eigen1'`, `'wtmean'`, `'min'` or `'max'` |
| `S.outputDir` | Where to save results |
| `S.outputPrefix` | First part of the output file name (default `'swarI'`) |
| `S.overwrite` | `false` skips subjects whose output already exists |

**Pointing the script at your data.** Edit `S.imageFile` to match your folder structure. It receives the subject, visit and session as text and returns the file path:

```matlab
% Example: <root>/<subject>/visit<v>/session<s>/rest/swarI.nii
S.imageFile = @(subject, visit, session) fullfile('/my/data', subject, ...
    ['visit' visit], ['session' session], 'rest', 'swarI.nii');

% Example: BIDS-like layout
S.imageFile = @(subject, visit, session) fullfile('/my/bids/derivatives', ...
    ['sub-' subject], ['ses-' session], 'func', ['sub-' subject '_task-rest_bold.nii.gz']);
```

If only a `.gz` version exists it is unzipped to a temporary folder automatically; your original files are never modified.

**Run:**

```matlab
extract_roi_timeseries        % all subjects in the list
extract_roi_timeseries(5)     % only row 5 of the list (useful for cluster job arrays)
```

For a SLURM array job you can use, for example: `matlab -batch "extract_roi_timeseries($SLURM_ARRAY_TASK_ID)"`.

**Output**, one file per subject/visit/session:

```
<outputDir>/<outputPrefix>_<extractValue>_ts_<subject>_<visit>_<session>.mat
```

Each file contains a struct `roi_data` with:
- `timeseries`: n_ROIs x n_timepoints
- `roi_names`: 1 x n_ROIs cell array of ROI file paths

### Step 2: Motion regression (not included)

Regress head-motion parameters (and, if desired, detrend) from the step 1 time series using your own code or the lab's `regressTs_movment.m`. Whatever you use, the output must:

- be a `.mat` file containing the same `roi_data` struct (with a `timeseries` field of n_ROIs x n_timepoints)
- follow the naming `<prefix>_<subject>_<visit>_<session>.mat`

The original pipeline produced `regmov_swarI_eigen1_ts_dt1_<subject>_<visit>_<session>.mat` (`dt1` = detrending option 1).

### Step 3: Temporal filtering

Open `hp_filter_roi_ts.m` and edit the settings:

| Setting | Meaning |
|---------|---------|
| `S.subjectListFile`, `S.subjectPadWidth` | As in step 1 |
| `S.tsDir` | Folder containing the input time series |
| `S.inputPrefix` | Input file name without `_<subject>_<visit>_<session>.mat`, e.g. `'regmov_swarI_eigen1_ts_dt1'` |
| `S.outputPrefix` | Prefix added to the output file name (default `'hp_'`) |
| `S.TR` | **Required.** Repetition time in seconds |
| `S.fl` | High-pass cutoff in Hz (`0` = off). Default `0.008` |
| `S.fh` | Low-pass cutoff in Hz (`0` = off). Default `0` |
| `S.filterOrder` | `[]` = automatic (3 cycles of the cutoff period) |

The filter type follows from the cutoffs: `fl > 0, fh = 0` gives a high-pass; `fl = 0, fh > 0` a low-pass; both > 0 a band-pass.

```matlab
hp_filter_roi_ts
```

Output is saved in the same folder as `<outputPrefix><inputName>`, e.g. `hp_regmov_swarI_eigen1_ts_dt1_0101_1_1.mat`. The script prints a summary of saved, missing and failed subjects.

Short scans: the filter order is automatically reduced if the scan has too few time points for the default order, and a note is printed. A high-pass filter with a very low cutoff needs many time points to work well; check the note for any subject where this happens.

### Step 4: Detrend, z-score and combine

Open `preprocess_roi_ts.m` and edit the settings:

| Setting | Meaning |
|---------|---------|
| `S.subjectListFile`, `S.subjectPadWidth` | As above |
| `S.tsDir` | Folder with the filtered time series |
| `S.inputPrefix` | e.g. `'hp_regmov_swarI_eigen1_ts_dt1'` |
| `S.roiIdx` | ROIs to keep, e.g. `[1:11]`; `[]` = all |
| `S.roiNames` | Names for the kept ROIs; `{}` = derived from the ROI file names |
| `S.outputFile` | Full path of the output `.mat` file |
| `S.onMissing` | `'error'` stops if a subject file is missing; `'skip'` warns and continues |

```matlab
preprocess_roi_ts
```

For each subject and ROI the time series is linearly detrended and z-scored (mean 0, standard deviation 1, using N-1).

**Output** (`S.outputFile`):
- `data`: 1 x N_subjects cell array; each cell is n_ROIs x n_timepoints
- `roi_names`: 1 x n_ROIs cell array
- `subjects`: N_subjects x 3 cell array of `{subject, visit, session}` in the same order as `data`

Always use `subjects` to match `data{i}` to a subject, especially if `S.onMissing = 'skip'` was used.

## Chaining the steps

The `inputPrefix` of each step must match the file name produced by the previous one:

| Step | Reads | Writes |
|------|-------|--------|
| 1 | 4D images | `swarI_eigen1_ts_<s>_<v>_<ses>.mat` |
| 2 | step 1 output | `regmov_swarI_eigen1_ts_dt1_<s>_<v>_<ses>.mat` |
| 3 | `inputPrefix = 'regmov_swarI_eigen1_ts_dt1'` | `hp_regmov_swarI_eigen1_ts_dt1_<s>_<v>_<ses>.mat` |
| 4 | `inputPrefix = 'hp_regmov_swarI_eigen1_ts_dt1'` | one combined `.mat` |

Changing `S.outputPrefix` or `S.extractValue` in step 1 changes the file names, so update `inputPrefix` in the later steps accordingly.

## Notes and caveats

- **ROI space.** MarsBaR resamples ROIs to the space of the functional image if they differ, but it's best to use ROIs already in the same space (e.g. MNI) and resolution as your data.
- **First eigenvariate (`eigen1`).** This is the first principal component of the voxels in the ROI, as computed by MarsBaR. `mean` is the simple average across voxels.
- **Filter design.** Step 3 uses a Hamming-windowed FIR filter (`fir1`) applied forwards and backwards (`filtfilt`), which gives zero phase shift. The lab's original `getFiltCoeffs` function is replaced by `fir1`; results should be very close but may not be identical.
- **Always check the TR** and the cutoffs for your dataset before filtering.
- **Quality control.** Spot-check a few subjects after each step (e.g., plot `roi_data.timeseries`) before running the full sample.

## Troubleshooting

| Message | Likely cause / fix |
|---------|--------------------|
| `SPM not found` / `MarsBaR not found` | Set `S.spmPath` / `S.marsbarPath`, or add them to the MATLAB path |
| `File not found: ...` (step 1) | `S.imageFile` doesn't produce the right path. Print it for one subject and check |
| `Unsupported ROI file type` | ROI must be `.nii`, `.nii.gz`, `.img` or `.mat` |
| `Set S.TR` | Enter the repetition time in seconds in step 3 |
| `fir1/filtfilt not found` | Signal Processing Toolbox is required for step 3 |
| `Missing file: ...` (step 4) | The previous step failed for that subject, or `inputPrefix` doesn't match; or set `S.onMissing = 'skip'` |
| Subject IDs lose leading zeros in file names | Set `S.subjectPadWidth` to the full ID width |

## Credits

Original scripts by Weidong Cai (Stanford Cognitive and Systems Neuroscience Laboratory), adapted for general use. If you use this pipeline in a publication, please cite the relevant tools (SPM, MarsBaR) and describe the filtering and normalization steps in your methods.
