# -*- coding: utf-8 -*-
"""Run once to generate icon.ico in the same directory."""

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import math

SIZE = 256

def make_icon():
    img = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    draw = ImageDraw.Draw(img)

    cx, cy, r = SIZE // 2, SIZE // 2, SIZE // 2 - 4

    # Deep space background circle
    draw.ellipse([cx - r, cy - r, cx + r, cy + r], fill=(10, 20, 60, 255))

    # Sun corona rays
    n_rays = 12
    for i in range(n_rays):
        angle = math.radians(i * 360 / n_rays)
        r1, r2 = r * 0.52, r * 0.75
        x1 = cx + r1 * math.cos(angle)
        y1 = cy + r1 * math.sin(angle)
        x2 = cx + r2 * math.cos(angle)
        y2 = cy + r2 * math.sin(angle)
        draw.line([x1, y1, x2, y2], fill=(255, 200, 50, 180), width=3)

    # Sun body
    sr = int(r * 0.42)
    draw.ellipse([cx - sr, cy - sr, cx + sr, cy + sr], fill=(255, 180, 0, 255))

    # Solar flare arc (bright white-yellow tongue)
    flare_r = int(r * 0.55)
    draw.arc(
        [cx - flare_r, cy - flare_r, cx + flare_r, cy + flare_r],
        start=-30, end=30,
        fill=(255, 255, 150, 240),
        width=10,
    )

    # Hot spot on sun surface
    spot_r = int(r * 0.10)
    spot_x = cx + int(r * 0.20)
    spot_y = cy - int(r * 0.15)
    draw.ellipse(
        [spot_x - spot_r, spot_y - spot_r, spot_x + spot_r, spot_y + spot_r],
        fill=(255, 255, 220, 255),
    )

    # Outer border
    draw.ellipse([cx - r, cy - r, cx + r, cy + r], outline=(255, 200, 50, 200), width=3)

    # Save as multi-size .ico
    sizes = [256, 128, 64, 48, 32, 16]
    icons = [img.resize((s, s), Image.LANCZOS) for s in sizes]
    out = Path(__file__).resolve().parent / "icon.ico"
    icons[0].save(out, format="ICO", sizes=[(s, s) for s in sizes],
                  append_images=icons[1:])
    print(f"Icon saved: {out}")

if __name__ == "__main__":
    make_icon()
