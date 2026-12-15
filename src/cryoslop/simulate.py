"""SLOP-Sim: physically lenient image formation. No CTF, no ice, no drift, no beam damage, no problem."""

from __future__ import annotations

import numpy as np


def random_rotations(n: int, rng: np.random.Generator) -> np.ndarray:
    """Uniform random rotations from unit quaternions, shape (n, 3, 3)."""
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack(
        [
            np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
            np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
            np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1),
        ],
        axis=1,
    )


def _gauss_filter(img: np.ndarray, apix: float, bfactor: float) -> np.ndarray:
    freqs = np.meshgrid(*[np.fft.fftfreq(n, d=apix) for n in img.shape], indexing="ij")
    s2 = sum(f * f for f in freqs)
    return np.fft.ifftn(np.fft.fftn(img) * np.exp(-bfactor * s2 / 4)).real


def _splat(coords: np.ndarray, weights: np.ndarray, n: int) -> np.ndarray:
    """Multilinear splat of points (in pixel units, origin at n//2) into an n^d grid."""
    dim = coords.shape[1]
    c = coords + n // 2
    base = np.floor(c).astype(int)
    frac = c - base
    out = np.zeros((n,) * dim)
    for corner in range(2**dim):
        offs = np.array([(corner >> d) & 1 for d in range(dim)])
        idx = base + offs
        w = weights * np.prod(np.where(offs, frac, 1 - frac), axis=1)
        ok = np.all((idx >= 0) & (idx < n), axis=1)
        np.add.at(out, tuple(idx[ok].T), w[ok])
    return out


def ground_truth(xyz: np.ndarray, z: np.ndarray, n: int, apix: float, bfactor: float) -> np.ndarray:
    return _gauss_filter(_splat(xyz / apix, z, n), apix, bfactor)


def project(xyz: np.ndarray, z: np.ndarray, rots: np.ndarray, n: int, apix: float, bfactor: float,
            snr: float, rng: np.random.Generator) -> np.ndarray:
    """Noisy projections of the atomic model along z after rotating by each R."""
    out = np.empty((len(rots), n, n))
    for i, R in enumerate(rots):
        p = _gauss_filter(_splat((xyz @ R.T)[:, :2] / apix, z, n), apix, bfactor)
        out[i] = p
    sigma = np.sqrt(out.var() / snr)
    out += rng.normal(scale=sigma, size=out.shape)
    return out
