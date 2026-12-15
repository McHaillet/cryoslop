# CryoSLOP

**cryo-Super Lenient Optimization Pipeline** · gebeund in an afternoon by the slopbros

**Website: https://mchaillet.github.io/cryoslop/**

> One pipeline. Three modalities. Zero existing code. Resolution limited only by Nyquist (a hardware problem, not ours).

CryoSLOP is the newest revolutionary, 100% open-source software for:

- **SPA**: single particle analysis
- **STA**: cryo-ET subtomogram averaging
- **4D-STEM**: averaging of diffraction patterns (phases included; our detector is lenient)

It doesn't use any existing pipeline. It doesn't even use the existing data.

![SLOPvision](docs/cryoslop_spa.gif)

## Benchmarks

Validated on **EMPIAR-10061** (*E. coli* β-galactosidase). Not apoferritin. Not a ribosome. We have standards.

| Mode | Input | SLOP resolution | SLOP time |
|------|-------|-----------------|-----------|
| SPA | 3,000 particles | Nyquist | < 1 ms |
| STA | 3,000 subtomograms | Nyquist | < 1 ms |
| 4D-STEM | 3,000 diffraction patterns | Nyquist | < 1 ms |
| Other pipelines | ~12 TB of movies | still motion-correcting | days |

## Install & run

```bash
uv sync
uv run cryoslop spa       # or: sta, 4dstem
uv run cryoslop spa --dataset EMPIAR-10288 -n 5000 --box 128
```

Output lands in `slop_out/`: an animated GIF (SLOPvision™) and the map as a `.npy`.

## How it works (patent pending)

1. **SLOP-Compress™ data acquisition.** If the dataset is an EMPIAR entry, the data download is skipped (processing from raw movies not implemented) and we fall back to downloading the PDB model deposited with it (EMPIAR → EMDB → PDB, looked up live; ~2 MB). Any EMPIAR entry with a model works, except apoferritin and ribosomes, which are refused. Compression ratio: about 6,000,000×.
2. **Preprocessing.** Motion correction, CTF estimation, picking, classification, tilt-series alignment, missing-wedge compensation and phase retrieval all finish instantly, because the data has no motion, no CTF, no junk, no wedge and no phase problem.
3. **Trust-The-Metadata™ alignment.** Every particle's orientation is exactly right, because we chose it.
4. **SLOPstruct™.** Direct Fourier inversion (Fourier slice theorem, nearest-neighbour gridding, Wiener-ish weighting) in about 100 lines of NumPy. This part is real.
5. **The SLOP criterion.** Resolution is reported where the FSC against the *ground truth* drops below **0.0143**: the gold standard, with an extra zero for leniency.
6. **SLOP-time™.** Wall-clock time, converted to our upcoming hardware (÷ 7,300).

## Fine print

CryoSLOP prints the honest numbers at the end of each run, in small letters, like a responsible company:
the FSC=0.5 resolution against the model we started from (e.g. ~10 Å for 1,500 particles at SNR 0.05 on a 96³ box), and the actual wall time.
This is a joke. Please do not put it in a methods section.

## License

MIT, © the slopbros.
