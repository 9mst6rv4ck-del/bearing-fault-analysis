# Bearing Fault Detection with Vibration Analysis

Detecting rolling-element bearing faults from vibration data with FFT and envelope analysis in Python.

## Goal
Show how bearing defects appear in vibration data, and test whether envelope analysis identifies
inner-race, outer-race and ball faults at their calculated defect frequencies. This is the same
technique used in predictive maintenance programs.

## Data
Public vibration data from the [Case Western Reserve University Bearing Data Center](https://engineering.case.edu/bearingdatacenter/download-data-file):
drive-end bearing (SKF 6205), motor at about 1797 rpm, 0 HP load.

| File | Condition | Sampling rate |
|---|---|---|
| 97.mat | Healthy bearing | 48 kHz (see notes) |
| 105.mat | Inner-race fault, 0.007 in | 12 kHz |
| 118.mat | Ball fault, 0.007 in | 12 kHz |
| 130.mat | Outer-race fault, 0.007 in (6:00) | 12 kHz |

The `.mat` files are not included. Download them from the link above into a folder named `cwru`.

## Method
1. **Raw spectrum:** FFT (Hann window) of each vibration signal.
2. **Envelope analysis:** band-pass filter at 2–5 kHz, where impacts excite structural resonances;
   Hilbert-transform envelope; then FFT of the envelope.
3. **Fault frequencies:** envelope peaks compared with defect frequencies calculated from shaft speed:
   outer race (BPFO) = 3.5848 × shaft speed, inner race (BPFI) = 5.4152 ×, rolling element = 4.7135 ×.
4. **Time-domain indicators:** RMS and kurtosis of each signal.

## Results
![Envelope spectra](envelope_spectra.png)

- **Outer-race fault:** dominant envelope peak at the calculated BPFO (about 107 Hz), with harmonics at 2×, 3× and 4×.
- **Inner-race fault:** dominant peak at the calculated BPFI (about 162 Hz), with harmonics and sidebands spaced
  at multiples of shaft speed. The inner race rotates with the shaft, so the defect moves in and out of the load zone.
- **Ball fault:** no clear peak at the rolling-element frequency; a small component near the cage frequency
  (about 12 Hz). Ball faults are known to be harder to detect in this dataset.
- **Healthy bearing:** no peaks at the fault frequencies.

![Raw spectra](raw_spectra.png)

The raw spectra show why the 2–5 kHz band was chosen: the faulty bearings carry strong energy at roughly
2.5–4 kHz, where each impact rings the bearing structure.

## Diagnostic summary and recommended actions
These recommendations treat the signals as if they came from plant equipment; the data itself is from a laboratory test rig.

| Bearing | Finding | Confidence | Recommended action |
|---|---|---|---|
| Outer-race fault (130) | Strong peak at BPFO with four harmonics | High | Schedule replacement at the next planned shutdown; trend vibration more often until then; check lubrication and mounting; confirm a spare is in stock |
| Inner-race fault (105) | Peak at BPFI with harmonics and shaft-speed sidebands | High | Plan replacement; increase monitoring frequency; inspect the removed bearing to confirm the diagnosis |
| Ball fault (118) | No clear rolling-element peak; small cage-frequency component | Low | Re-measure with longer recordings and other sensor locations; trend over time before acting |
| Healthy (97) | No peaks at fault frequencies | — | Continue routine monitoring |

In practice, each finding would be documented in a work order in the maintenance management system, and the removed bearing inspected to confirm the root cause.

## Notes and limitations
- The healthy-bearing file is treated as 48 kHz, following reports that the CWRU baseline files were recorded
  at that rate. To check, the script's printed "1x peak" for this file should be near the shaft speed (about 29.9 Hz).
- These results cover one load (0 HP) and one fault size (0.007 in). A fuller study would cover all loads and fault sizes.

## How to run
```bash
python3 -m pip install -r requirements.txt
python3 bearing_fft.py
```

Tools: Python, NumPy, SciPy, Matplotlib.
