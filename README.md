# Analysis code for: *Distinct cortical plasticity patterns associated with gene therapy and cochlear implantation in children with congenital deafness*

This repository contains the custom MATLAB code used to derive the EEG microstate and fNIRS
activation / functional-connectivity / nodal-degree measures reported in the accompanying
manuscript.

- **Version:** 1.0.0
- **License:** MIT (see `LICENSE`)
- **Tested with:** MATLAB R2023b on Windows 11

---

## 1. Contents

| File | Purpose |
|---|---|
| `Activation_and_Functional_Connectivity_Code.m` | Extracts per-participant, per-trial HbO activation, channel-wise and ROI-wise functional connectivity, and nodal degree from preprocessed fNIRS concentration data. |
| `Microstate_Analysis_Code.m` | Runs the microstate pipeline on preprocessed EEGLAB `.set` datasets: individual map identification, group / grand / grand-grand mean maps, template sorting, back-fitting, and export of temporal-dynamics parameters. |
| `README.md` | This file. |
| `LICENSE` | MIT license text. |

The two scripts are **independent** and may be run in either order.

---

## 2. Requirements

### 2.1 fNIRS script

- MATLAB R2018b or newer (base MATLAB only — no toolboxes required).
- No third-party dependencies.

### 2.2 EEG microstate script

- MATLAB (a recent release; R2023b was used for the manuscript).
- [EEGLAB](https://sccn.ucsd.edu/eeglab/) on the MATLAB path.
- [MICROSTATELAB](https://github.com/ThomasKoenigBern/microstates) installed as an EEGLAB plugin,
  including its bundled published template sets (`Koenig2002`, `Custo2017`).
- The script calls `eeglab('nogui')` and `eegplugin_microstatelab`; both must resolve without
  manual path editing.

---

## 3. Input data

### 3.1 fNIRS

The script expects the following layout under a single data root:

```
<dataRoot>/
├── T1/
│   ├── CI/Spline/data.mat
│   └── GT/Spline/data.mat
├── T2/
│   ├── CI/Spline/data.mat
│   └── GT/Spline/data.mat
└── T3/
    ├── CI/Spline/data.mat
    └── GT/Spline/data.mat
```

Each `data.mat` must contain a struct variable `NIRS` with two fields:

| Field | Condition |
|---|---|
| `NIRS.oxy1` | music |
| `NIRS.oxy2` | story |

Each field is a **cell array with one cell per participant**, in the original acquisition order.
Each cell holds an array of size `time × channel × trial` (a `time × 1 × channel × trial` array is
also accepted and is reshaped automatically). Values are HbO concentration changes in source units
after spline motion correction and band-pass filtering. Each trial spans **−5 s to +15 s**
relative to block onset; the 5 s preceding onset serve as the pre-stimulus baseline.

The data root defaults to the folder containing the script. If the expected file is not found,
a folder-selection dialog opens.

> **Note.** 42 channels are required. The single CI–T2 participant acquired with 43 channels has
> channel 19 removed by the script before analysis.

### 3.2 EEG

The script prompts for:

1. an **input directory** containing one sub-folder per group, each containing one sub-folder per
   condition, each holding EEGLAB `.set` files:

   ```
   <inputDir>/
   ├── GT/
   │   ├── rest/*.set
   │   └── task/*.set
   └── CI/
       ├── rest/*.set
       └── task/*.set
   ```

2. an **output directory**, under which a timestamped results folder is created.

Subject identifiers are parsed from the file name: the substring before the first underscore.
For example, `S01_rest.set` yields subject `S01`.

The `.set` files must already contain the **fully preprocessed** data described in the Methods:
average-referenced, artifact-corrected (ICA, ±100 µV rejection), and additionally filtered to
**2–20 Hz**. The script applies **no further filtering**; it goes directly to global-field-power
peak extraction and clustering.

---

## 4. Script 1 — `Activation_and_Functional_Connectivity_Code.m`

### 4.1 Running

Open the file in MATLAB and press **Run** (F5), or call the entry block from the command window.
Results are returned to the workspace as the struct `results`.

### 4.2 Parameters (set at the top of the script)

| Parameter | Value | Meaning |
|---|---|---|
| `samplingRate` | `3.90625` Hz | Sampling rate of the preprocessed data (reported as 3.91 Hz in the Methods). |
| `timeWindow` | `[5 15]` s | Averaging window for activation, expressed on the **stored time axis**, which begins 5 s before block onset. It therefore corresponds to **0–10 s post-stimulus**, the window reported in the Methods (samples 20–59, `round(t × samplingRate)`). |

### 4.3 Processing

1. Load `data.mat` for each group × visit.
2. Remove the extra channel from the 43-channel CI–T2 participant if present.
3. Set the participant-specific bad channels (hard-coded table, see §6) to `NaN`.
4. Extract the analysis window and compute, per trial:
   - **Activation** — temporal mean HbO over the window, per channel.
   - **Connectivity** — Pearson correlation between all valid channel pairs. **Negative
     correlations are set to zero**; pairs involving an invalid channel are `NaN`. The diagonal of
     a valid channel is set to 1.
   - **Nodal degree** — number of positive, finite entries in each row of the connectivity matrix,
     **including the self-connection**, so a fully connected valid channel has degree ≥ 1. Channels
     with no finite edge are `NaN`.
   - **ROI summaries** — mean activation and mean nodal degree per ROI; ROI-to-ROI mean
     connectivity computed over the full channel block, **including the diagonal**.

### 4.4 ROI channel mapping

| ROI | Channels |
|---|---|
| Prefrontal cortex (PFC) | 1–20 |
| Left auditory cortex | 28–33 |
| — left ATL | 28–30 |
| — left SPT | 31–33 |
| Right auditory cortex | 37–42 |
| — right ATL | 37–39 |
| — right SPT | 40–42 |

### 4.5 Output

A single struct with a fixed hierarchy:

```
results.(group).(visit).(task)(participantIndex)
```

with `group ∈ {CI, GT}`, `visit ∈ {T1, T2, T3}`, `task ∈ {music, story}`. Each element contains:

| Field | Size | Description |
|---|---|---|
| `participantIndex` | scalar | Position in the original cell array. |
| `trialIndices` | 1 × nTrials | Trial indices. |
| `excludedChannels` | vector | Channels set to `NaN` for this participant. |
| `activation` | 42 × nTrials | Mean HbO per channel. |
| `connectivity` | 42 × 42 × nTrials | Connectivity matrix. |
| `nodeDegree` | 42 × nTrials | Nodal degree. |
| `regionActivation` | 7 × nTrials | Mean activation per ROI. |
| `regionNodeDegree` | 7 × nTrials | Mean nodal degree per ROI. |
| `regionConnectivity` | 7 × 7 × nTrials | ROI-to-ROI mean connectivity (symmetric). |
| `regionNames` | cell | ROI order. |

`results.metadata` records the sampling rate, window, sample indices, channel order, ROI
definitions, bad-channel table, and source file name. No pooling across participants or trials is
performed; group-level statistics were computed outside this script (see §6).

---

## 5. Script 2 — `Microstate_Analysis_Code.m`

### 5.1 Running

Open the file in MATLAB and press **Run** (F5). Two folder-selection dialogs appear: input
directory, then output directory. A timestamped folder is created under the output directory, and a
copy of the script itself is saved there to document the parameters used.

### 5.2 Parameters

| Stage | Parameter | Value |
|---|---|---|
| Clustering | Algorithm | k-means (`UseAAHC = false`) |
| | Number of classes | 4 (`MinClasses = MaxClasses = 4`) |
| | Restarts | 20 |
| | Cluster on GFP peaks | yes |
| | Polarity-invariant | yes |
| | Map normalization | yes |
| Back-fitting | Classes | 4 |
| | Peak fit | no (continuous back-fitting) |
| | Smoothness penalty `lambda` | 0.3 |
| | Smoothing window `b` | 30 ms |
| Sorting | Template | `Koenig2002`, 4 classes |

### 5.3 Pipeline

1. Load all `.set` files and tag each dataset with subject, group and condition.
2. Identify individual microstate maps per dataset (`pop_FindMSMaps`).
3. Identify mean maps per group × condition, grand-mean maps per group, and a grand-grand-mean map
   across all groups and conditions (`pop_CombMSMaps`).
4. Sort the grand-grand-mean maps against the published `Koenig2002` template set, then sort every
   individual / mean / grand-mean map against the sorted grand-grand-mean maps (`pop_SortMSMaps`).
5. Save `.set` files and map figures.
6. Back-fit in three configurations (`pop_FitMSMaps`):
   - each participant's **own** maps,
   - the **grand-grand-mean** maps,
   - the published **`Koenig2002`** templates.
7. Export temporal-dynamics parameters (mean GFP, mean duration, time coverage, occurrence,
   transition probabilities) to CSV and plotted figures (`pop_SaveMSParameters`,
   `pop_ShowMSParameters`).
8. Export maps for Ragu (`pop_RaguMSMaps`).

### 5.4 Output folders

| Folder | Contents |
|---|---|
| `1_Set files with microstate maps per dataset` | Per-dataset `.set` with fitted maps. |
| `2_Set files with mean microstate maps` | Group / grand / grand-grand mean maps. |
| `3_Png files with microstate maps per dataset` | Per-dataset map figures. |
| `4_Png files with mean microstate maps` | Mean map figures. |
| `5_Csv files of temporal dynamics parameters` | Parameter tables, one CSV per back-fitting configuration. |
| `6_Png files of plotted temporal dynamics parameters` | Plotted parameter figures. |

The manuscript reports the back-fitting results obtained with the published canonical templates;
the outputs of the other two configurations are retained for completeness and for the template
validation analyses.

---

## 6. Scope and limitations

**Not included in this deposit.** The scripts operate on already-preprocessed data. The following
steps were performed with third-party software or graphical tools and are therefore not part of
this archive:

- fNIRS: raw-intensity to optical-density conversion, modified Beer–Lambert law, spline motion
  correction, temporal filtering, HbO/HbR decorrelation (HOMER3), and channel quality screening
  (FC-NIRS).
- EEG: filtering, re-referencing, epoching, ICA-based artifact removal, amplitude-threshold
  rejection, baseline correction and trial concatenation (EEGLAB and custom scripts).
- All group-level statistical testing (SPSS 26.0, Stata 18.0, GraphPad Prism 10.5.0), including
  FDR correction.

**Dataset-specific settings.** `Activation_and_Functional_Connectivity_Code.m` contains a hard-coded bad-channel
table (`datasetExclusions`) indexed by participant position, reflecting the exclusions applied in
this study. It also contains one participant-specific channel-removal rule (CI–T2, participant 5).
Both must be reviewed and edited before the script is applied to any other dataset; the table is
not a general-purpose quality-control procedure.

**Connectivity conventions.** Because negative correlations are set to zero before averaging,
the reported "mean functional connectivity" is the mean of the positive part of the correlation
matrix, and nodal degree counts a self-connection for every valid channel. These conventions are
stated here so that the exported values can be interpreted and reproduced exactly.

**Data availability.** Participant-level EEG and fNIRS data are not included in this deposit due
to participant privacy and institutional requirements. De-identified data may be requested from
the Lead Contact, subject to ethical approval.

---

## 7. License and citation

Released under the MIT License; see `LICENSE`.

If you use this code, please cite both the archived software (DOI shown on the Zenodo record)
and the accompanying article.

Contact: Yilai Shu (yilai_shu@fudan.edu.cn), Fei Chen (fchen@sustech.edu.cn),
Wuqing Wang (wwuqing@eent.shmu.edu.cn).
