# Conversion scripts

- `code/convert_herff.py`: converts the OSF `ak3dp` NumPy/CSV files (`P##_sEEG.npy`, `P##_stimuli.npy`, `P##_channels.npy`, `P##_electrode_locations.csv`) into continuous BrainVision IEEE `float32` BIDS-iEEG format while omitting `P##_audio.npy` voice recordings.
- `code/bv.py`: BrainVision IEEE `float32` header/marker/signal writer and TSV/JSON helper functions.
- `code/summary.json`: run-count and duration summary (`30` participants, `30` runs, `3.4725` hours).
