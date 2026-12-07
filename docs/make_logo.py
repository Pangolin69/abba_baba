#!/usr/bin/env python3
"""Draw the abba_baba.py logo: a home-computer start-up screen in 8-bit style, with block letters
built from dashed scan lines and a striped 'tape loading' border. The glyphs are drawn here for
this logo. Writes docs/img/logo.svg (with a blinking cursor) and docs/img/logo.png."""
import os
import random

from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "img")
SCREEN, INK = "#40318D", "#7869C4"
STRIPES = ["#7869C4", "#9AD284", "#C46C71", "#D5DF7C", "#75CEC8", "#8E5029", "#FFFFFF", "#40318D", "#B86962"]

G = {
    "A": "..##..|.####.|##..##|######|##..##|##..##|##..##",
    "B": "#####.|##..##|##..##|#####.|##..##|##..##|#####.",
    "C": ".####.|##..##|##....|##....|##....|##..##|.####.",
    "D": "####..|##.##.|##..##|##..##|##..##|##.##.|####..",
    "E": "######|##....|##....|#####.|##....|##....|######",
    "F": "######|##....|##....|#####.|##....|##....|##....",
    "H": "##..##|##..##|##..##|######|##..##|##..##|##..##",
    "I": ".####.|..##..|..##..|..##..|..##..|..##..|.####.",
    "K": "##..##|##.##.|####..|###...|####..|##.##.|##..##",
    "L": "##....|##....|##....|##....|##....|##....|######",
    "N": "##..##|###.##|######|######|##.###|##..##|##..##",
    "O": ".####.|##..##|##..##|##..##|##..##|##..##|.####.",
    "P": "#####.|##..##|##..##|#####.|##....|##....|##....",
    "R": "#####.|##..##|##..##|#####.|####..|##.##.|##..##",
    "S": ".####.|##..##|##....|.####.|....##|##..##|.####.",
    "T": "######|..##..|..##..|..##..|..##..|..##..|..##..",
    "U": "##..##|##..##|##..##|##..##|##..##|##..##|.####.",
    "V": "##..##|##..##|##..##|##..##|##..##|.####.|..##..",
    "X": "##..##|##..##|.####.|..##..|.####.|##..##|##..##",
    "Y": "##..##|##..##|##..##|.####.|..##..|..##..|..##..",
    "1": "..##..|.###..|..##..|..##..|..##..|..##..|.####.",
    "4": "....##|...###|..####|.##.##|######|....##|....##",
    "*": "......|##..##|.####.|######|.####.|##..##|......",
    "-": "......|......|......|######|......|......|......",
    "_": "......|......|......|......|......|......|######",
    ".": "......|......|......|......|......|..##..|..##..",
    "'": "..##..|..##..|.##...|......|......|......|......",
    " ": "......|......|......|......|......|......|......",
}


def runs(text):
    """Horizontal runs (column, row, length) of lit pixels for a text line, 7 columns per glyph."""
    out = []
    for i, ch in enumerate(text):
        for r, row in enumerate(G[ch].split("|")):
            c = 0
            while c < 6:
                if row[c] == "#":
                    s = c
                    while c < 6 and row[c] == "#":
                        c += 1
                    out.append((i * 7 + s, r, c - s))
                else:
                    c += 1
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    W, H, B = 960, 330, 26
    rects = []                                   # (x, y, w, h, colour)
    rnd = random.Random(64)
    y = 0
    while y < H:                                 # striped border, as while a tape loads
        hgt = rnd.choice([4, 6, 6, 8, 10]); rects.append((0, y, W, hgt, rnd.choice(STRIPES))); y += hgt
    rects.append((B, B, W - 2 * B, H - 2 * B, SCREEN))

    def line(text, px, y0, dash=True):
        w = len(text) * 7 * px - px
        x0 = (W - w) // 2
        for c, r, n in runs(text):
            if dash:                             # each run of pixels is one dash on a scan line
                rects.append((x0 + c * px, y0 + r * px, n * px - max(2, px // 3), px - max(1, px // 3), INK))
            else:
                rects.append((x0 + c * px, y0 + r * px, n * px, px - max(1, px // 3), INK))
        return x0, w

    line("**** ABBA_BABA.PY V1.1 ****", 3, 48, dash=False)
    x0, w = line("ABBA-BABA", 10, 92)
    for x in range(x0, x0 + w, 18):              # dashed rule under the title
        rects.append((x, 176, 10, 4, INK))
    line("PATTERSON'S D  F4-RATIO  HYBRID INDEX", 3, 198, dash=False)
    line("UNIVERSITY OF HELSINKI", 3, 232, dash=False)
    rx, rw = line("READY.", 3, 266, dash=False)
    cursor = (rx + rw + 6, 266, 18, 21)          # blinking block cursor

    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
           'role="img" aria-label="abba_baba.py logo">']
    for x, y, w_, h_, c in rects:
        svg.append(f'<rect x="{x}" y="{y}" width="{w_}" height="{h_}" fill="{c}"/>')
    cx, cy, cw, ch = cursor
    svg.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" fill="{INK}">'
               '<animate attributeName="opacity" values="1;1;0;0" dur="1.1s" repeatCount="indefinite"/></rect>')
    svg.append("</svg>")
    with open(os.path.join(OUT, "logo.svg"), "w") as f:
        f.write("\n".join(svg))

    im = Image.new("RGB", (W, H)); d = ImageDraw.Draw(im)
    for x, y, w_, h_, c in rects + [(cx, cy, cw, ch, INK)]:
        d.rectangle([x, y, x + w_ - 1, y + h_ - 1], fill=c)
    im.save(os.path.join(OUT, "logo.png"))


if __name__ == "__main__":
    main()
