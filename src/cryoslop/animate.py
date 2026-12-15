"""SLOPvision(TM): the animation that peer-reviews itself."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402

PINK, CYAN, LIME, BG = "#ff3ea5", "#2de2e6", "#b6ff3b", "#0d0221"


def render(frames: list[dict], truth: np.ndarray, out: Path, mode_name: str, dataset: str) -> Path:
    plt.rcParams.update({"text.color": "w", "axes.labelcolor": "w", "xtick.color": "w", "ytick.color": "w",
                         "font.family": "monospace"})
    fig = plt.figure(figsize=(12, 6.4), facecolor=BG)
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 0.42], hspace=0.25, wspace=0.25,
                          left=0.04, right=0.98, top=0.86, bottom=0.04)
    ax_raw, ax_rec, ax_tru, ax_fsc = (fig.add_subplot(gs[0, i]) for i in range(4))
    ax_txt = fig.add_subplot(gs[1, :])
    for a in (ax_raw, ax_rec, ax_tru, ax_txt):
        a.set_axis_off()
    ax_fsc.set_facecolor(BG)
    for s in ax_fsc.spines.values():
        s.set_color(CYAN)

    fig.suptitle(f"CryoSLOP  //  {mode_name}  //  {dataset}", color=PINK, fontsize=17, weight="bold")
    mid = truth.shape[0] // 2
    tru_img = truth.sum(axis=0)
    ax_tru.imshow(tru_img, cmap="magma")
    ax_tru.set_title("deposited model\n(what we were aiming for)", color="w", fontsize=9)
    im_raw = ax_raw.imshow(frames[0]["raw"], cmap="gray")
    ax_raw.set_title("raw input", color="w", fontsize=9)
    im_rec = ax_rec.imshow(frames[0]["vol"].sum(axis=0), cmap="magma")
    ax_rec.set_title("CryoSLOP reconstruction", color="w", fontsize=9)
    (line,) = ax_fsc.plot([], [], color=LIME, lw=2.5)
    ax_fsc.axhline(0.5, color=CYAN, ls=":", lw=1)
    ax_fsc.axhline(0.0143, color=PINK, ls="--", lw=1)
    ax_fsc.text(0.02, 0.06, "SLOP criterion (0.0143)", color=PINK, fontsize=7, transform=ax_fsc.transAxes)
    f0 = frames[0]["freq"]
    ax_fsc.set_xlim(0, f0[-1])
    ax_fsc.set_ylim(-0.05, 1.05)
    ax_fsc.set_xlabel("spatial frequency (1/A)", fontsize=8)
    ax_fsc.set_title("FSC vs. ground truth\n(the answer key)", color="w", fontsize=9)
    txt = ax_txt.text(0.5, 0.85, "", ha="center", va="center", fontsize=13, color=LIME, weight="bold")
    ax_txt.set_xlim(0, 1)
    ax_txt.set_ylim(0, 1)
    ax_txt.text(0.0, 0.47, "CryoSLOP", color=LIME, fontsize=10, va="center")
    ax_txt.text(0.0, 0.17, "Other pipelines", color="#888", fontsize=10, va="center")
    bar_us = ax_txt.barh(0.47, 0.0, left=0.16, height=0.2, color=LIME)[0]
    bar_them = ax_txt.barh(0.17, 0.0, left=0.16, height=0.2, color="#555")[0]
    lab_us = ax_txt.text(0.17, 0.47, "", color=BG, fontsize=9, va="center", weight="bold")
    lab_them = ax_txt.text(0.17, 0.17, "", color="#aaa", fontsize=9, va="center")
    them_steps = ["importing movies", "importing movies (still)", "waiting for GPU queue", "motion correction 1%",
                  "motion correction 2%", "re-reading the manual", "motion correction 3%", "CTF estimation 0%"]
    _ = mid

    def update(i):
        fr = frames[min(i, len(frames) - 1)]
        im_raw.set_data(fr["raw"])
        im_raw.set_clim(fr["raw"].min(), fr["raw"].max())
        proj = fr["vol"].sum(axis=0)
        im_rec.set_data(proj)
        im_rec.set_clim(proj.min(), proj.max())
        line.set_data(fr["freq"], fr["fsc"])
        sparkle = "*" * (1 + i % 4)
        txt.set_text(f"{sparkle} {fr['count']:>6d} {fr['unit']}   |   SLOP resolution: {fr['slop_res']:.2f} A   |   "
                     f"SLOP time: {fr['slop_time']} {sparkle}")
        frac = min(1.0, (i + 1) / len(frames))
        bar_us.set_width(0.82 * frac)
        lab_us.set_text("DONE. publishing in Nature" if frac >= 1 else f"{100 * frac:.0f}%")
        bar_them.set_width(0.82 * 0.004 * (i + 1))
        lab_them.set_x(0.17 + 0.82 * 0.004 * (i + 1) + 0.005)
        lab_them.set_text(them_steps[min(i // 3, len(them_steps) - 1)] + "...")
        return im_raw, im_rec, line, txt

    n = len(frames) + 6  # hold the last frame so everyone can admire it
    anim = FuncAnimation(fig, update, frames=n, blit=False)
    anim.save(out, writer=PillowWriter(fps=3))
    plt.close(fig)
    return out
