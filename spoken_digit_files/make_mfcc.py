# MFCC input for the spoken-digit task (program spoken_multi, input=mask, bands=13, steps=16).
# Reads the FSDD recordings (https://github.com/Jakobovski/free-spoken-digit-dataset, folder recordings/,
# files <digit>_<speaker>_<index>.wav, 8 kHz) of the speakers Jackson, Nicolas, Theo and Yweweler and writes
# one line per utterance: 13 x 16 values, coefficient by coefficient (the 16 time steps of coefficient 1,
# then those of coefficient 2, ...), followed by the digit. Order: speaker, digit, index 0-49, so that
# split_block=50 trains on indices 0-24 and tests on 25-49.
# MFCC as in Dawidek et al., Adv. Funct. Mater. 31, 2008389 (2021) and Vidamour et al., Nanotechnology 33,
# 485203 (2022): 13 coefficients per 50 ms window (no overlap), here with pre-emphasis 0.97, Hamming window,
# 26 mel filters, log and DCT-II. The number of windows depends on the utterance (2-45); every coefficient
# is resampled by linear interpolation onto 16 time steps, so that all utterances have the same length.
# Usage: python3 make_mfcc.py path/to/recordings > fsdd4_mfcc13x16.data
import sys
import numpy as np
from scipy.io import wavfile
from scipy.fft import rfft, dct

SPEAKERS = ['jackson', 'nicolas', 'theo', 'yweweler']
NCEP, NFILT, WIN, NT = 13, 26, 0.050, 16


def mel_fb(nfilt, nfft, sr):
    m = lambda f: 2595 * np.log10(1 + f / 700)
    im = lambda x: 700 * (10 ** (x / 2595) - 1)
    pts = im(np.linspace(0, m(sr / 2), nfilt + 2))
    bins = np.floor((nfft + 1) * pts / sr).astype(int)
    fb = np.zeros((nfilt, nfft // 2 + 1))
    for i in range(1, nfilt + 1):
        l, c, r = bins[i - 1], bins[i], bins[i + 1]
        fb[i - 1, l:c] = (np.arange(l, c) - l) / max(c - l, 1)
        fb[i - 1, c:r] = (r - np.arange(c, r)) / max(r - c, 1)
    return fb


def mfcc(sig, sr):
    sig = sig.astype(float)
    sig = sig / (np.abs(sig).max() + 1e-12)
    sig = np.append(sig[0], sig[1:] - 0.97 * sig[:-1])
    n = int(WIN * sr)
    nfft = 1 << (n - 1).bit_length()
    nfr = max(1, 1 + (len(sig) - n) // n)
    sig = np.pad(sig, (0, max(0, nfr * n - len(sig))))
    fr = np.stack([sig[i * n:(i + 1) * n] * np.hamming(n) for i in range(nfr)])
    pw = np.abs(rfft(fr, nfft)) ** 2 / nfft
    e = np.log(pw @ mel_fb(NFILT, nfft, sr).T + 1e-10)
    return dct(e, type=2, axis=1, norm='ortho')[:, :NCEP]          # [windows, 13]


def resample(q, nt):
    t0, t1 = np.linspace(0, 1, len(q)), np.linspace(0, 1, nt)
    return np.stack([np.interp(t1, t0, q[:, c]) for c in range(q.shape[1])])   # [13, nt]


rec = sys.argv[1]
for s in SPEAKERS:
    for d in range(10):
        for k in range(50):
            sr, x = wavfile.read('%s/%d_%s_%d.wav' % (rec, d, s, k))
            v = resample(mfcc(x, sr), NT).ravel()
            print(' '.join('%.6g' % a for a in v), d)
