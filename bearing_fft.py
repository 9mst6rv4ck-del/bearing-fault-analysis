"""
Bearing fault detection with FFT and envelope analysis (CWRU bearing dataset).
Compares a healthy drive-end bearing (SKF 6205) with inner-race, ball and
outer-race faults, and checks each signal for the faults' characteristic frequencies.
"""
import pathlib
import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, filtfilt, hilbert
from scipy.stats import kurtosis
import matplotlib.pyplot as plt

DATA = pathlib.Path("cwru")
FILES = {                            # file number: (label, sampling rate in Hz)
    97:  ("Healthy", 48000),         # checked below with the running-speed peak
    105: ("Inner-race fault", 12000),
    118: ("Ball fault", 12000),
    130: ("Outer-race fault", 12000),
}
BAND = (2000, 5000)                  # band-pass range for envelope analysis (Hz)
MULT = {                             # fault frequency as a multiple of shaft speed (SKF 6205)
    "BPFO (outer race)": (3.5848, "tab:red"),
    "BPFI (inner race)": (5.4152, "tab:green"),
    "Rolling element":   (4.7135, "tab:purple"),
}


def load(num):
    """Return the drive-end vibration signal and motor speed for one file."""
    m = loadmat(DATA / f"{num}.mat")
    key = f"X{num:03d}_DE_time"
    if key not in m:
        raise KeyError(f"{key} not found; keys in file: {[k for k in m if not k.startswith('__')]}")
    rpm_key = f"X{num:03d}RPM"
    rpm = float(m[rpm_key].ravel()[0]) if rpm_key in m else 1797.0
    return m[key].ravel(), rpm


def amplitude_spectrum(x, fs):
    """Single-sided amplitude spectrum with a Hann window."""
    x = x - np.mean(x)
    win = np.hanning(len(x))
    spec = np.abs(np.fft.rfft(x * win)) * 2 / np.sum(win)
    return np.fft.rfftfreq(len(x), 1 / fs), spec


def envelope_spectrum(x, fs, band):
    """Band-pass filter, take the Hilbert envelope, then its spectrum."""
    b, a = butter(4, [band[0] / (fs / 2), band[1] / (fs / 2)], btype="band")
    envelope = np.abs(hilbert(filtfilt(b, a, x)))
    return amplitude_spectrum(envelope, fs)


def peak_near(freqs, spec, target, tol=0.05):
    """Largest peak within +/-5% of a target frequency, and its height relative to the median."""
    sel = (freqs > target * (1 - tol)) & (freqs < target * (1 + tol))
    i = np.argmax(spec[sel])
    noise = np.median(spec[(freqs > 10) & (freqs < 500)])
    return freqs[sel][i], spec[sel][i] / noise


def main():
    fig1, ax1 = plt.subplots(len(FILES), 1, figsize=(9, 10), sharex=True)
    fig2, ax2 = plt.subplots(len(FILES), 1, figsize=(9, 10), sharex=True)
    print(f"{'file':>4}  {'condition':<17} {'RMS (g)':>8} {'kurtosis':>8} {'1x peak':>8}  envelope peaks")
    for i, (num, (label, fs)) in enumerate(FILES.items()):
        x, rpm = load(num)
        shaft = rpm / 60
        f, s = amplitude_spectrum(x, fs)
        fe, se = envelope_spectrum(x, fs, BAND)

        sel = (f > 20) & (f < 40)                       # running-speed check, should be near rpm/60
        one_x = f[sel][np.argmax(s[sel])]
        peaks = {name: peak_near(fe, se, m * shaft) for name, (m, _) in MULT.items()}
        print(f"{num:>4}  {label:<17} {np.sqrt(np.mean(x**2)):8.3f} {kurtosis(x, fisher=False):8.2f} "
              f"{one_x:8.2f}  " + "; ".join(f"{n}: {pf:.1f} Hz ({r:.1f}x)" for n, (pf, r) in peaks.items()))

        ax1[i].plot(f, s, lw=0.5)
        ax1[i].set_xlim(0, 6000)
        ax1[i].set_title(f"{label} ({num}.mat)")
        ax2[i].plot(fe, se, lw=0.8)
        ax2[i].set_xlim(0, 500)
        ax2[i].set_title(f"{label} ({num}.mat), shaft speed {shaft:.2f} Hz")
        for name, (m, color) in MULT.items():
            ax2[i].axvline(m * shaft, ls="--", lw=0.9, color=color, label=name)
    ax2[0].legend(loc="upper right", fontsize=8)
    ax1[-1].set_xlabel("frequency (Hz)")
    ax2[-1].set_xlabel("frequency (Hz)")
    fig1.suptitle("Raw vibration spectra")
    fig2.suptitle("Envelope spectra with calculated fault frequencies")
    fig1.tight_layout()
    fig2.tight_layout()
    fig1.savefig("raw_spectra.png", dpi=200)
    fig2.savefig("envelope_spectra.png", dpi=200)
    print("\nSaved raw_spectra.png and envelope_spectra.png")


if __name__ == "__main__":
    main()