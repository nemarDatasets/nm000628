[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000628-blue)](https://doi.org/10.82901/nemar.nm000628)

# SpeechTargets: Dataset of Speech Production in intracranial Electroencephalography

## Overview

Derivative BIDS-iEEG (`BIDS 1.10.0`, `DatasetType: derivative`, BrainVision IEEE `float32`) conversion of the **SpeechTargets** stereotactic electroencephalography (sEEG) dataset (`https://osf.io/ak3dp/`, `doi:10.17605/osf.io/ak3dp`, licensed under `CC-BY-4.0`), in which clinical `2048 Hz` Micromed SD LTM recordings were downsampled to `1024 Hz` by the upstream authors prior to release, accompanying Verwoert, Ottenhoff, Tousseyn, van Dijk, Kubben, and Herff (2025, *Cell Reports*, 44(9), 116241, `https://doi.org/10.1016/j.celrep.2025.116241`).

## Citation

- **Dataset (`SourceDatasets`):** Maxime Verwoert and Christian Herff (2025). *SpeechTargets*. Open Science Framework, `https://doi.org/10.17605/osf.io/ak3dp` (https://osf.io/ak3dp/).
- **Primary publication:** Maxime Verwoert, Maarten C. Ottenhoff, Simon Tousseyn, Johannes P. van Dijk, Pieter L. Kubben, and Christian Herff (2025). Moving beyond the motor cortex: A brain-wide evaluation of target locations for intracranial speech neuroprostheses. *Cell Reports*, 44(9), 116241. `https://doi.org/10.1016/j.celrep.2025.116241`.

## Source

- URL: https://osf.io/ak3dp/
- DOI: https://doi.org/10.17605/osf.io/ak3dp
- Version: OSF assigns this project no version number, so `SourceDatasets` records the project's last-modified date, `2026-09-03`.

## Cohort, reading-aloud tasks, and included files

- **Participants, channels, and electrode contacts (`30` of `30` participants in `osf.io/ak3dp/`):** `sub-P01` through `sub-P30` (`participants.tsv`), one continuous BrainVision run per participant (`sub-P##/ieeg/sub-P##_task-wordproduction_ieeg.vhdr/.vmrk/.eeg`), totalling **`3.4725` hours** across **`3,343` `SEEG` channels** (`3,439` total channels in `*_channels.tsv` = `3,343 SEEG + 60 TRIG + 30 ECG + 6 MISC`, `60`–`133` total channels per participant) and **`3,807` implanted contact coordinate rows** in `*_electrodes.tsv` (note that `3,249` is the grey- and white-matter contact subset analyzed in Verwoert et al., 2025).
- **Overt Dutch word and sentence reading-aloud tasks (`task-wordproduction`):** Native Dutch-speaking patients undergoing clinical sEEG monitoring for medication-resistant epilepsy read `100` Dutch stimuli aloud from a computer screen, with each trial followed by a `1-s` rest interval (STAR Methods, Verwoert et al., 2025):
  - **`sub-P01`–`sub-P10` (`10` participants, unique words `UW`):** `100` unique Dutch words presented for `2 s` each. As stated in STAR Methods of Verwoert et al. (2025), these first `10` participants were previously published in *SingleWordProductionDutch-iBIDS* (Verwoert et al., 2022, *Scientific Data*, 9, 434, `https://doi.org/10.1038/s41597-022-01542-9`; `https://doi.org/10.17605/osf.io/nrgx6`) and were combined with `20` newly recorded participants (`sub-P11`–`sub-P30`) in the upstream `SpeechTargets` OSF release (`osf.io/ak3dp/`). The earlier 10-participant release is also published on NEMAR (`https://doi.org/10.82901/nemar.nm000371.v1.0.2`), so the recordings of `sub-P01`–`sub-P10` appear in both datasets; do not count these participants twice when combining them.
  - **`sub-P11`–`sub-P20` (`10` participants, repeated words `RW`):** `20` Dutch words relevant to locked-in communication presented in random order across `5` blocks (`100` trials).
  - **`sub-P21`–`sub-P30` (`10` participants, unique sentences `US`):** `100` unique Dutch sentences read aloud (`sub-P21`–`sub-P26` with participant-selected presentation duration; `sub-P27`–`sub-P30` with keypress trial termination).
- **Voice audio omitted (`P##_audio.npy`):** The upstream OSF `ak3dp` project also distributes `48 kHz` microphone speech recordings (`P##_audio.npy`). Those audio files are **not included** in this BIDS repository because voice recordings of participants are personally identifying.
- **Included repository files:** Root BIDS metadata (`dataset_description.json`, `participants.tsv`, `participants.json`, `README`, `CHANGES`, `LICENSE`), per-subject `sub-P##/ieeg/` BrainVision recordings, channel tables (`*_channels.tsv`), run-length-encoded stimulus events (`*_events.tsv`, `*_events.json`), native-space contact coordinates and Destrieux/Fischl anatomical labels (`*_electrodes.tsv`, `*_electrodes.json`, `*_coordsystem.json`), and conversion scripts under `code/` (`code/convert_herff.py`, `code/bv.py`). No `sourcedata/` directory is included in this repository.

## Acquisition, upstream preprocessing, and BIDS conversion

- **Acquisition and upstream downsampling (`2048 Hz -> 1024.0 Hz`):** Neural signals were recorded using one or two `64`-channel **Micromed SD LTM** amplifiers (`Micromed S.p.A., Treviso, Italy`, `50 Hz` line frequency) from **Dixi Medical Microdeep** intracerebral depth shafts (`0.8 mm` diameter, `2 mm` contact length, `1.5 mm` inter-contact distance, `5`–`19` shafts per patient) referenced online to a neurologist-selected white-matter contact (`WMR`), synchronized via LabStreamingLayer and `T-Rex`. Recordings originally sampled at `2048 Hz` were downsampled to `1024 Hz` by the original authors prior to deposit in `osf.io/ak3dp/` (`DatasetType: derivative`, `SamplingFrequency: 1024.0` across all `30` runs; physical amplitude units are not specified in the upstream `.npy` arrays and are recorded as `n/a`, preserving the upstream `float32` numerical scale unchanged).
- **Events and electrode coordinates:** Per-sample stimulus string arrays (`P##_stimuli.npy`) were run-length encoded into onset/duration/trial-label rows in `*_events.tsv`, and native-space contact coordinates and anatomical atlas labels (`P##_electrode_locations.csv`) were mapped to `*_electrodes.tsv` (`iEEGCoordinateSystem: Other`).
- **Channel status:** Five of the `3,439` channels are marked `bad` in `*_channels.tsv`, because they are constant for the whole recording: `PULS+`, `BEAT+` and `SpO2+` in `sub-P03`, and `BEAT+` and `SpO2+` in `sub-P06`. All five are auxiliary channels (`MISC`), not brain signals. `PULS+` in `sub-P06` is not constant, but its values vary by only 0.12 and its rhythm does not match the pulse in the `EKG+` channel, so check it before use.

## Data-use terms (`CC-BY-4.0`)

This BIDS dataset is distributed under the **Creative Commons Attribution 4.0 International (`CC-BY-4.0`)** license declared on the upstream OSF `SpeechTargets` repository (`https://osf.io/ak3dp/`, `doi:10.17605/osf.io/ak3dp`; see `LICENSE`). Users may share and adapt the material with attribution to the original authors, OSF dataset, and *Cell Reports* publication.

## Ethics approval and informed consent

Reported verbatim in the *Experimental Model and Study Participant Details* section of Verwoert et al. (2025, *Cell Reports*, `https://doi.org/10.1016/j.celrep.2025.116241`) and recorded in `dataset_description.json` (`EthicsApprovals`):

> "All participants joined the study voluntarily and signed written informed consent. The study has been approved by the Institutional Review Boards of both Maastricht Unviversity (METC 2018-0451) and Epilepsy Center Kempenhaeghe."
