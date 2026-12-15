"""SLOPstruct: direct Fourier inversion with nearest-neighbour gridding.

Alignment is performed by the patented Trust-The-Metadata(TM) algorithm: the
orientations are exactly the ones we simulated, so they are 100% correct.
"""

from __future__ import annotations

import numpy as np


class FourierSlopper:
    def __init__(self, n: int, pad: int = 2, wiener: float = 1.0):
        self.n, self.p, self.wiener = n, n * pad, wiener
        p = self.p
        self.acc = np.zeros(p**3, dtype=np.complex128)
        self.wgt = np.zeros(p**3)
        k = np.fft.fftfreq(p) * p
        kx, ky = np.meshgrid(k, k, indexing="ij")
        inside = kx**2 + ky**2 < (p // 2 - 1) ** 2
        self._mask = inside.ravel()
        self._k2 = np.stack([kx.ravel()[self._mask], ky.ravel()[self._mask], np.zeros(self._mask.sum())], 1)
        self.count = 0

    def slice_ft(self, img: np.ndarray) -> np.ndarray:
        """Real-space projection -> centred 2D Fourier slice."""
        n, p = self.n, self.p
        padded = np.zeros((p, p))
        o = (p - n) // 2
        padded[o:o + n, o:o + n] = img
        return np.fft.fft2(np.fft.ifftshift(padded))

    def insert(self, slices_ft: np.ndarray, rots: np.ndarray) -> None:
        p = self.p
        idx, vals = [], []
        for F, R in zip(slices_ft, rots):
            k3 = np.rint(self._k2 @ R).astype(np.int64) % p
            idx.append((k3[:, 0] * p + k3[:, 1]) * p + k3[:, 2])
            vals.append(F.ravel()[self._mask])
        idx = np.concatenate(idx)
        vals = np.concatenate(vals)
        m = p**3
        self.acc += np.bincount(idx, vals.real, m) + 1j * np.bincount(idx, vals.imag, m)
        self.wgt += np.bincount(idx, None, m)
        self.count += len(rots)

    def volume(self) -> np.ndarray:
        n, p = self.n, self.p
        F = (self.acc / (self.wgt + self.wiener)).reshape(p, p, p)
        vol = np.fft.fftshift(np.fft.ifftn(F).real)
        o = (p - n) // 2
        return vol[o:o + n, o:o + n, o:o + n]


def fsc(a: np.ndarray, b: np.ndarray, apix: float):
    n = a.shape[0]
    A, B = np.fft.fftn(a), np.fft.fftn(b)
    k = np.fft.fftfreq(n)
    kk = np.sqrt(sum(g**2 for g in np.meshgrid(k, k, k, indexing="ij")))
    shell = np.rint(kk * n).astype(int).ravel()
    num = np.bincount(shell, (A * B.conj()).real.ravel())
    da = np.bincount(shell, (np.abs(A) ** 2).ravel())
    db = np.bincount(shell, (np.abs(B) ** 2).ravel())
    nsh = n // 2
    curve = num[:nsh] / np.sqrt(da[:nsh] * db[:nsh] + 1e-30)
    freq = np.arange(nsh) / (n * apix)
    return freq, curve


def resolution_at(freq: np.ndarray, curve: np.ndarray, threshold: float) -> float:
    below = np.where(curve[1:] < threshold)[0]
    i = below[0] + 1 if len(below) else len(curve) - 1
    return 1.0 / freq[max(i, 1)]
