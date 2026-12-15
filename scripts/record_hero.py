"""Record the landing page's hero animation to an MP4, frame by frame.

    uvx --from playwright playwright install chromium   # once
    uv run --with playwright --with imageio-ffmpeg python scripts/record_hero.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import imageio_ffmpeg
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "index.html"
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "cryoslop_hero.mp4"
FPS, SECONDS, WIDTH = 30, 12, 640  # the page loops every 12 s (9 s build-up + 3 s hold)

# Take control of the page's clock so every frame is exactly 1/FPS apart.
CLOCK = """
window.__t = 0; window.__cbs = [];
performance.now = () => window.__t;
window.requestAnimationFrame = cb => { window.__cbs.push(cb); return 1; };
window.__step = dt => { window.__t += dt; const c = window.__cbs; window.__cbs = []; c.forEach(f => f(window.__t)); };
matchMedia = (orig => q => q.includes('reduced-motion') ? {matches: false, addEventListener() {}} : orig(q))(matchMedia.bind(window));
"""

with sync_playwright() as p:
    browser = p.chromium.launch()
    page = browser.new_page(viewport={"width": 1240, "height": 900}, device_scale_factor=2)
    page.add_init_script(CLOCK)
    page.goto(PAGE.as_uri())
    page.evaluate("document.fonts.ready")
    page.evaluate("window.__step(0)")
    stage = page.locator(".stage")
    page.evaluate(f"document.querySelector('.stage').style.cssText += 'width:{WIDTH}px;border-radius:0'")
    box = stage.bounding_box()
    w, h = int(box["width"] * 2) // 2 * 2, int(box["height"] * 2) // 2 * 2
    writer = imageio_ffmpeg.write_frames(str(OUT), (w, h), fps=FPS, codec="libx264", quality=None,
                                         pix_fmt_in="rgb24", macro_block_size=2,
                                         output_params=["-crf", "27", "-preset", "slow", "-movflags", "+faststart"])
    writer.send(None)
    from PIL import Image
    import io
    for i in range(FPS * SECONDS):
        page.evaluate(f"window.__step({1000 / FPS})")
        png = stage.screenshot()
        img = Image.open(io.BytesIO(png)).convert("RGB").crop((0, 0, w, h))
        writer.send(img.tobytes())
    writer.close()
    browser.close()
print(OUT, f"{OUT.stat().st_size / 1e6:.1f} MB")
