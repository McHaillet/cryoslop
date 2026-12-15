"""CryoSLOP command line. Usage: cryoslop {spa,sta,4dstem} [options]"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np

from . import __version__, empiar, hype, pdb, simulate
from .reconstruct import FourierSlopper, fsc, resolution_at

def run(args: argparse.Namespace) -> None:
    rng = np.random.default_rng(args.seed)
    mode_name, unit, _ = hype.MODES[args.mode]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    hype.say(hype.BANNER.format(version=__version__))
    hype.say(f"  mode     : {mode_name}")
    t_all = time.perf_counter()

    if args.dataset.upper().startswith("EMPIAR-"):
        # Look up the EMDB map(s) this EMPIAR entry belongs to, and the PDB model fitted in them.
        desc, size, pdb_id = empiar.resolve(args.dataset)
        hype.say(f"  dataset  : {args.dataset}  ({desc})")
        hype.say(f"\n[1/4] Acquiring {args.dataset} ({size}) ...")
        # Skip data download (processing from raw movies not implemented).
        # Fall back to the deposited PDB model and simulate the data from it.
        hype.say("      EMPIAR dataset -> skip data download (processing from raw movies not implemented)")
        hype.say(f"      falling back to PDB {pdb_id} ...")
        path = pdb.fetch(pdb_id)
    else:
        raise NotImplementedError("Only EMPIAR datasets are supported (and then only their PDB models).")
    hype.say(f"      done. Downloaded {path.stat().st_size / 1e6:.1f} MB instead of {size}.")
    units = {"KB": 1e-3, "MB": 1, "GB": 1e3, "TB": 1e6, "PB": 1e9}
    num, _, unit = size.partition(" ")
    if unit.upper() in units and num.replace(".", "", 1).isdigit():
        ratio = float(num) * units[unit.upper()] / max(path.stat().st_size / 1e6, 1e-3)
        hype.say(f"      (SLOP-Compress(TM) ratio: ~{ratio:,.0f}x. Lossless, probably.)")
    xyz, z = pdb.load_atoms(path)

    n = args.box
    extent = 2 * np.max(np.linalg.norm(xyz, axis=1))
    apix = args.apix or round(extent * 1.1 / n, 2)
    hype.say(f"      {len(z):,} atoms, box {n}^3 @ {apix} A/px (Nyquist {2 * apix:.2f} A)")

    hype.say("\n[2/4] Preprocessing")
    for label, note in hype.STAGES[args.mode]:
        hype.progress(label, note, args.fast)

    hype.say(f"\n[3/4] SLOP-refining {args.n:,} {unit} (alignment: Trust-The-Metadata(TM))")
    truth = simulate.ground_truth(xyz, z, n, apix, args.bfactor)
    slopper = FourierSlopper(n, wiener=args.wiener)
    checkpoints = sorted(set(np.unique(np.geomspace(8, args.n, args.frames).astype(int)).tolist() + [args.n]))
    frames, done, t_rec = [], 0, 0.0
    for stop in checkpoints:
        rots = simulate.random_rotations(stop - done, rng)
        imgs = simulate.project(xyz, z, rots, n, apix, args.bfactor, args.snr, rng)
        t0 = time.perf_counter()
        slices = np.stack([slopper.slice_ft(im) for im in imgs])
        if args.mode == "4dstem":
            # "Diffraction patterns" with phases. Our detector is very lenient.
            raw = np.log1p(np.abs(np.fft.fftshift(slices[-1])))
            o = (slopper.p - n) // 2
            raw = raw[o:o + n, o:o + n]
        else:
            raw = imgs[-1]
        slopper.insert(slices, rots)
        vol = slopper.volume()
        t_rec += time.perf_counter() - t0
        done = stop
        freq, curve = fsc(vol, truth, apix)
        r05 = resolution_at(freq, curve, 0.5)
        rslop = resolution_at(freq, curve, 0.0143)
        hype.say(f"  {done:>7,d} {unit:<20s} honest {r05:6.2f} A   SLOP {rslop:6.2f} A   SLOP-time {hype.slop_time(t_rec)}")
        frames.append(dict(raw=raw, vol=vol, freq=freq, fsc=curve, count=done, unit=unit,
                           slop_res=rslop, slop_time=hype.slop_time(t_rec)))

    hype.say("\n[4/4] Rendering SLOPvision(TM) animation ...")
    from .animate import render

    gif = render(frames, truth, out / f"cryoslop_{args.mode}.gif", mode_name, args.dataset)
    np.save(out / f"cryoslop_{args.mode}_map.npy", frames[-1]["vol"].astype(np.float32))
    wall = time.perf_counter() - t_all

    hype.say("\n" + "=" * 78)
    hype.say(f"  FINAL SLOP RESOLUTION : {frames[-1]['slop_res']:.2f} A   (Nyquist-limited: a hardware problem, not ours)")
    hype.say(f"  SLOP PROCESSING TIME  : {hype.slop_time(t_rec)}")
    hype.say(f"  animation             : {gif}")
    hype.say("=" * 78)
    hype.say(f"  {hype.quote()}")
    hype.say(f"\n  fine print: honest FSC=0.5 resolution vs. the model we started from: {r05:.2f} A;")
    hype.say(f"  actual wall time {wall:.1f} s on this machine.\n")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="cryoslop", description="cryo-Super Lenient Optimization Pipeline, by the slopbros")
    ap.add_argument("mode", choices=list(hype.MODES), help="spa | sta | 4dstem (they are all the same, that's the revolution)")
    ap.add_argument("--dataset", default="EMPIAR-10061",
                    help="any EMPIAR entry with a deposited PDB model (default: EMPIAR-10061, beta-galactosidase)")
    ap.add_argument("-n", type=int, default=3000, help="number of particles/subtomograms/patterns")
    ap.add_argument("--box", type=int, default=96)
    ap.add_argument("--apix", type=float, default=None, help="pixel size in A (default: fit the molecule)")
    ap.add_argument("--snr", type=float, default=0.05)
    ap.add_argument("--bfactor", type=float, default=20.0, help="B-factor in A^2, applied as a gentle blur")
    ap.add_argument("--wiener", type=float, default=1.0)
    ap.add_argument("--frames", type=int, default=14)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default="slop_out")
    ap.add_argument("--fast", action="store_true", help="skip the dramatic progress bars")
    ap.add_argument("--version", action="version", version=f"cryoslop {__version__}")
    run(ap.parse_args(argv))


if __name__ == "__main__":
    main()
