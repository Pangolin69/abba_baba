#!/usr/bin/env python3
"""Draw the README badges as local SVG files (docs/img/badge_*.svg), so that they display
without any outside badge service. Text widths are measured with DejaVu Sans where available."""
import os

from PIL import ImageFont

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "img")
FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
BADGES = [
    ("python", "python", "3.8 or later", "#40318D"),
    ("dependencies", "dependencies", "NumPy, matplotlib", "#5B4BB0"),
    ("license", "license", "MIT", "#4E8A3E"),
    ("version", "version", "1.1.0", "#A8474D"),
]


def width(text, font):
    return int(font.getlength(text)) if font else 7 * len(text)


def badge(label, value, colour):
    font = ImageFont.truetype(FONT, 11) if os.path.exists(FONT) else None
    lw, vw = width(label, font) + 12, width(value, font) + 12
    w = lw + vw
    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="20" role="img" aria-label="{label}: {value}">
<rect rx="3" width="{w}" height="20" fill="#555"/>
<rect rx="3" x="{lw}" width="{vw}" height="20" fill="{colour}"/>
<rect x="{lw}" width="4" height="20" fill="{colour}"/>
<g fill="#fff" font-family="DejaVu Sans,Verdana,Geneva,sans-serif" font-size="11" text-anchor="middle">
<text x="{lw / 2}" y="14">{label}</text>
<text x="{lw + vw / 2}" y="14">{value}</text>
</g>
</svg>
'''


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for name, label, value, colour in BADGES:
        with open(os.path.join(OUT, f"badge_{name}.svg"), "w") as f:
            f.write(badge(label, value, colour))
    print("badges written to", OUT)
