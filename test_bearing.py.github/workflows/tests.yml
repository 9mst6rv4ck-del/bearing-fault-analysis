import numpy as np
from bearing_fft import envelope_spectrum, MULT


def test_fault_multipliers_match_bearing_geometry():
    n, d, D = 9, 0.3126, 1.537          # SKF 6205: ball count, ball and pitch diameters (in)
    ratio = d / D
    assert abs(n / 2 * (1 - ratio) - MULT["BPFO (outer race)"][0]) < 1e-3
    assert abs(n / 2 * (1 + ratio) - MULT["BPFI (inner race)"][0]) < 1e-3


def test_envelope_recovers_modulation_rate():
    fs, rate = 12000, 107.0
    t = np.arange(0, 2.0, 1 / fs)
    signal = (1 + 0.8 * np.cos(2 * np.pi * rate * t)) * np.sin(2 * np.pi * 3000 * t)
    f, s = envelope_spectrum(signal, fs, (2000, 5000))
    band = (f > 50) & (f < 500)
    assert abs(f[band][np.argmax(s[band])] - rate) < 1.0
