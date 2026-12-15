"""Marketing department."""

from __future__ import annotations

import random
import sys
import time

BANNER = r"""
   ______                 _____ __    ____  ____
  / ____/______  ______  / ___// /   / __ \/ __ \
 / /   / ___/ / / / __ \ \__ \/ /   / / / / /_/ /
/ /___/ /  / /_/ / /_/ /___/ / /___/ /_/ / ____/
\____/_/   \__, /\____//____/_____/\____/_/
          /____/   cryo-Super Lenient Optimization Pipeline
                   v{version}  |  (c) the slopbros  |  100% open source, 0% existing pipelines
                   gebeund in an afternoon
"""

MODES = {
    "spa": ("Single Particle Analysis", "particles", "micrographs"),
    "sta": ("Subtomogram Averaging", "subtomograms", "tilt series"),
    "4dstem": ("4D-STEM Averaging", "diffraction patterns", "scan positions"),
}

STAGES = {
    "spa": [
        ("Motion correction", "particles agreed not to move"),
        ("CTF estimation", "no CTF detected; defocus = 0 nm, perfectly in focus"),
        ("Particle picking", "picked 100.0% of particles, 0 false positives"),
        ("2D classification", "1 class, all of them good"),
        ("Ab-initio model", "skipped, we already know the answer"),
    ],
    "sta": [
        ("Tilt-series alignment", "fiducials replaced with vibes"),
        ("Missing-wedge compensation", "wedge located; it was never missing"),
        ("Tomogram reconstruction", "skipped, subtomograms are just particles that need a hug"),
        ("Template matching", "the template matched itself, 100% confidence"),
        ("Subtomogram extraction", "extracted every particle; also the ones that aren't there"),
    ],
    "4dstem": [
        ("Probe deconvolution", "probe was an infinitely sharp delta, how convenient"),
        ("Phase retrieval", "phases were measured directly (lenient detector)"),
        ("Scan distortion correction", "scan coil was honest"),
        ("Diffraction pattern centring", "everything is already at the centre of attention"),
        ("Real-space crossover", "we stay in Fourier space, like adults"),
    ],
}


def say(msg: str = "", delay: float = 0.0) -> None:
    print(msg, flush=True)
    if delay:
        time.sleep(delay)


def progress(label: str, note: str, fast: bool) -> None:
    width = 32
    for i in range(0 if fast else width + 1):
        bar = "#" * i + "." * (width - i)
        sys.stdout.write(f"\r  {label:<30s} [{bar}] {100 * i // width:3d}%")
        sys.stdout.flush()
        if not fast:
            time.sleep(0.006)
    sys.stdout.write(f"\r  {label:<30s} [{'#' * width}] done  -> {note}\n")


def slop_time(seconds: float) -> str:
    """Convert wall-clock time to SLOP-time (measured on our upcoming hardware)."""
    return f"{seconds / 7.3e3 * 1e3:.2f} ms"


def quote() -> str:
    return random.choice([
        '"I processed the dataset before I collected it." - a satisfied user',
        '"Our facility cancelled its GPU order." - anonymous facility manager',
        '"It reconstructed my grant renewal." - PI, probably',
        '"Resolution so high the atoms are nervous." - Nature (pending)',
    ])
