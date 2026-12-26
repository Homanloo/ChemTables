"""Generate crisp PNG app icons for ChemTables PWA from the benzene-hexagon emblem."""
import os
import re
from pathlib import Path
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "assets"

MARK_INNER = re.sub(
    r"</?svg[^>]*>",
    "",
    (ASSETS / "mark.svg").read_text(encoding="utf-8"),
).strip()

ICON_SVG = """
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512">
  <defs>
    <linearGradient id="bg" x1="0" y1="0" x2="1" y2="1">
      <stop offset="0%" stop-color="#091f2a"/>
      <stop offset="55%" stop-color="#0c3640"/>
      <stop offset="100%" stop-color="#0b5452"/>
    </linearGradient>
    <pattern id="grid" width="32" height="32" patternUnits="userSpaceOnUse">
      <path d="M 32 0 L 0 0 0 32" fill="none" stroke="#8ce8de" stroke-opacity="0.08" stroke-width="1.5"/>
    </pattern>
  </defs>
  <rect width="512" height="512" rx="{rx}" fill="url(#bg)"/>
  <rect width="512" height="512" rx="{rx}" fill="url(#grid)"/>
  <g transform="translate({pad},{pad}) scale({scale})">
    {mark}
  </g>
</svg>
"""


def render_icon(page, filename, size, rx, pad, scale):
    svg = ICON_SVG.format(rx=rx, pad=pad, scale=scale, mark=MARK_INNER)
    page.set_viewport_size({"width": size, "height": size})
    page.set_content(
        f'<!doctype html><html><body style="margin:0;background:transparent;overflow:hidden;">'
        f'<div style="width:{size}px;height:{size}px;">{svg}</div></body></html>'
    )
    page.screenshot(path=str(ASSETS / filename), omit_background=(rx > 0))
    print("Generated", filename)


def main():
    exe = os.getenv("BROWSER_EXE", r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=exe if Path(exe).exists() else None)
        page = browser.new_page(device_scale_factor=1)
        # Standard rounded icons (emblem 368px = 9.2 * 40)
        render_icon(page, "icon-192.png", 192, 108, 72, 9.2)
        render_icon(page, "icon-512.png", 512, 108, 72, 9.2)
        # Maskable adaptive icon (emblem 304px = 7.6 * 40 inside 80% safe zone)
        render_icon(page, "icon-maskable-512.png", 512, 0, 104, 7.6)
        # Apple touch icon (emblem 352px = 8.8 * 40)
        render_icon(page, "apple-touch-icon.png", 180, 0, 80, 8.8)
        browser.close()


if __name__ == "__main__":
    main()
