# ECG Notch Filtering and QRS Detection

Python digital signal processing study comparing fixed 60 Hz IIR notch filtering against FFT-based adaptive notch filtering for power-line interference removal on MIT-BIH Arrhythmia Database Record 105, evaluated with Pan-Tompkins QRS detection.

Built by **Mohammad Bazzar** and **Bashar Ghosheh** at Birzeit University.

## Why This Project

Power-line interference (50/60 Hz) overlaps ECG diagnostic bands and can distort beat-detection algorithms. Fixed notch filters work well when mains frequency is stable, while adaptive peak tracking targets scenarios where mains frequency drifts slightly off nominal.

## Method & Tech Stack

- **Tech stack:** Python 3.10+, `wfdb`, `numpy`, `scipy`, `matplotlib`
- **Pipeline (`main.py`):**
  1. Fetch MIT-BIH Record 105 (channel 0, 360 Hz) and expert beat annotations via `wfdb`.
  2. Apply a zero-phase IIR notch filter centered at `60.0 Hz` (`Q = 30`).
  3. Locate the dominant spectral peak in `55–65 Hz` via FFT and apply a zero-phase IIR notch filter (`Q = 30`) centered on that detected frequency.
  4. Run Pan-Tompkins processing on both outputs: 5–12 Hz Butterworth bandpass, differentiation, squaring, and 150 ms moving-window integration.
  5. Evaluate residual 60 Hz FFT magnitude, SNR, and one-to-one beat-matching accuracy (150 ms tolerance window) against expert ground-truth annotations.

## Results (MIT-BIH Record 105)

| Metric | Fixed 60 Hz Notch | Adaptive FFT Notch |
| --- | ---: | ---: |
| Target / detected frequency | 60.00 Hz | 60.01 Hz |
| Residual 60 Hz magnitude | 1.97 | 1.96 |
| SNR | 36.42 dB | 36.42 dB |
| QRS detection accuracy | 93.40% | 93.40% |
| Missed beats (FN) | 128 | 128 |
| False detections (FP) | 53 | 53 |

Total detected beats reported in the paper: **2,616**. Because Record 105 sits very close to nominal 60 Hz (detected at 60.01 Hz), both filters produced matching QRS detection metrics while the adaptive filter tracked the 0.01 Hz offset.

### Post-Filtering Comparison

![Adaptive and fixed notch-filtered ECG signals and frequency spectra](results/post-filtering-comparison.png)

*Figure 3 from [Paper.pdf](Paper.pdf): time-domain ECG and frequency spectra after fixed and adaptive notch filtering.*

## Setup and Run

Python 3.10+ and internet access (for PhysioNet/WFDB download) are required.

```powershell
# Windows PowerShell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt

# Print metrics only (headless / no blocking plot windows)
python main.py --no-plots

# Print metrics and display time/frequency and Pan-Tompkins stage plots
python main.py
```

On Linux/macOS, replace `py -3` with `python3` and activate via `source .venv/bin/activate`.

## What We Learned

- On clean mains-locked recordings like MIT-BIH Record 105, a fixed `Q = 30` zero-phase notch filter performs identically to global FFT peak tracking; adaptive tracking pays off mainly when line frequency drifts or varies over time (which would require short-time / windowed tracking rather than a single full-record FFT).
- Zero-phase filtering (`scipy.signal.filtfilt`) preserves QRS timing alignment so detected peaks can be matched fairly against ground-truth beat timestamps.

## Files

- `main.py` — WFDB data loader, fixed & adaptive notch filters, Pan-Tompkins detector, metrics, and plots
- `requirements.txt` — Python dependencies
- [`Paper.pdf`](Paper.pdf) — project report
- `results/post-filtering-comparison.png` — Figure 3 comparison plot

## License

[MIT](LICENSE)
