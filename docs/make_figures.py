#!/usr/bin/env python3
"""Rebuild the figures of the README from the bundled test data: the ABBA-BABA schematic, the
terminal screenshots and the two example plots. Run from the repository root:
    python docs/make_figures.py
"""
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image, ImageDraw, ImageFont

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG = os.path.join(ROOT, "docs", "img")
RUN = os.path.join(ROOT, "docs", "example_output")
PY = [sys.executable, os.path.join(ROOT, "abba_baba.py")]
MONO = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"
BG, FG, PROMPT, BAR = "#262056", "#D3CEFF", "#9AD284", "#40318D"


# ------------------------------------------------------------------ schematic
def schematic():
    A, B = "#6E6E6E", "#D55E00"
    # tips are drawn in the order that keeps each gene tree free of crossing branches
    panels = [
        ("BBAA", "species tree topology", [("P1", "P2", 1.0), ("P1P2", "P3", 2.0)], "P1P2",
         {"P1": "B", "P2": "B", "P3": "A", "O": "A"}, ["P1", "P2", "P3", "O"]),
        ("ABBA", "P2 and P3 share the derived allele", [("P2", "P3", 1.0), ("P2P3", "P1", 2.0)], "P2P3",
         {"P1": "A", "P2": "B", "P3": "B", "O": "A"}, ["P1", "P2", "P3", "O"]),
        ("BABA", "P1 and P3 share the derived allele", [("P1", "P3", 1.0), ("P1P3", "P2", 2.0)], "P1P3",
         {"P1": "B", "P2": "A", "P3": "B", "O": "A"}, ["P1", "P3", "P2", "O"]),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6))
    for ax, (name, sub, joins, mut, alleles, order) in zip(axes, panels):
        tips = {k: i for i, k in enumerate(order)}
        x = {k: float(v) for k, v in tips.items()}; y = {k: 0.0 for k in tips}
        for a, b, h in joins:
            node = a + b
            nx = (x[a] + x[b]) / 2
            for c in (a, b):
                ax.plot([x[c], nx], [y[c], h], color="0.15", lw=1.6)
            x[node], y[node] = nx, h
        last = joins[-1][0] + joins[-1][1]
        root = 3.0
        ax.plot([x[last], (x[last] + 3) / 2], [y[last], root], color="0.15", lw=1.6)
        ax.plot([3, (x[last] + 3) / 2], [0, root], color="0.15", lw=1.6)
        # mutation from A to B on the branch above the node `mut`
        mx, my = x[mut], y[mut]
        px, py = x[last], y[last]
        t = 0.45
        bx, by = mx + t * (px - mx), my + t * (py - my)
        ax.plot([bx - 0.13, bx + 0.13], [by, by], color=B, lw=3.2, solid_capstyle="butt")
        ax.annotate("A → B", (bx + 0.16, by), fontsize=9, color=B, va="center")
        for k, v in tips.items():
            allele = alleles[k]
            ax.text(v, -0.32, k, ha="center", va="top", fontsize=11)
            ax.text(v, -0.78, allele, ha="center", va="top", fontsize=13, fontweight="bold",
                    color=B if allele == "B" else A)
        ax.set_title(f"{name}\n", fontsize=13, fontweight="bold", loc="center")
        ax.text(1.5, 3.42, sub, ha="center", fontsize=9.5, color="0.3")
        ax.set_xlim(-0.5, 3.5); ax.set_ylim(-1.35, 3.3); ax.axis("off")
    fig.text(0.5, 0.015, "Incomplete lineage sorting makes ABBA and BABA equally likely; "
             "gene flow between P2 and P3 adds ABBA sites only.", ha="center", fontsize=10, style="italic")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(os.path.join(IMG, "abba_baba_schematic.png"), dpi=200)
    plt.close(fig)


# ------------------------------------------------------------------ terminal screenshots
def run(args):
    r = subprocess.run(PY + args, cwd=ROOT, capture_output=True, text=True)
    return (r.stdout + r.stderr).rstrip("\n")


def aligned(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    w = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    return "\n".join("  ".join(x.ljust(w[i]) for i, x in enumerate(r)).rstrip() for r in rows)


def screenshot(lines, name, title="abba_baba"):
    font = ImageFont.truetype(MONO, 15) if os.path.exists(MONO) else ImageFont.load_default(size=15)
    cw, lh = font.getlength("M"), 21
    width = int(max(len(t) for _, t in lines) * cw) + 48
    height = len(lines) * lh + 70
    im = Image.new("RGB", (width, height), BG); d = ImageDraw.Draw(im)
    d.rectangle([0, 0, width, 34], fill=BAR)
    for i, c in enumerate(["#C46C71", "#D5DF7C", "#9AD284"]):
        d.ellipse([16 + i * 22, 11, 28 + i * 22, 23], fill=c)
    d.text((width / 2, 17), title, font=font, fill=FG, anchor="mm")
    for i, (kind, t) in enumerate(lines):
        d.text((24, 50 + i * lh), t, font=font, fill=PROMPT if kind == "cmd" else FG)
    im.save(os.path.join(IMG, name))


def screenshots():
    os.makedirs(RUN, exist_ok=True)
    help_txt = run(["-h"])
    screenshot([("cmd", "$ python abba_baba.py -h")] + [("out", l) for l in help_txt.split("\n")],
               "screenshot_help.png", "abba_baba.py -h")

    D = os.path.join("docs", "example_output", "D.tsv")
    cmd1 = ["dtrios", "-i", "test_data/simulated.vcf.gz", "-s", "test_data/sets.txt",
            "-t", "test_data/trios.txt", "--f4-reps", "20", "-o", D, "-p", "docs/img/example_dstats.png",
            "--annotate-f4"]
    log1 = run(cmd1)
    lines = [("cmd", "$ python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets.txt \\"),
             ("cmd", "      -t test_data/trios.txt --f4-reps 20 -o D.tsv -p D.png --annotate-f4")]
    lines += [("out", l.replace("docs/example_output/", "").replace("docs/img/example_dstats.png", "D.png"))
              for l in log1.split("\n")]
    lines += [("cmd", "$ grep -v '^#' D.tsv | cut -f1-8,11,12 | column -t")]
    keep = [0, 1, 2, 3, 4, 5, 6, 7, 10, 11]
    rows = [l for l in open(os.path.join(ROOT, D)) if not l.startswith("#")]
    sub = [[r.rstrip("\n").split("\t")[i] for i in keep] for r in rows]
    w = [max(len(r[i]) for r in sub) for i in range(len(keep))]
    lines += [("out", "  ".join(x.ljust(w[i]) for i, x in enumerate(r)).rstrip()) for r in sub]
    screenshot(lines, "screenshot_dtrios.png", "dtrios")

    HI = os.path.join("docs", "example_output", "hybrid_index.tsv")
    cmd2 = ["hybrid-index", "-i", "test_data/simulated.vcf.gz", "-s", "test_data/sets.txt", "-1", "popA",
            "-2", "popC", "-o", HI, "-p", "docs/img/example_triangle.png",
            "--sites-out", os.path.join("docs", "example_output", "aims.tsv")]
    log2 = run(cmd2)
    lines = [("cmd", "$ python abba_baba.py hybrid-index -i test_data/simulated.vcf.gz -s test_data/sets.txt \\"),
             ("cmd", "      -1 popA -2 popC -o hybrid_index.tsv -p triangle.png --sites-out aims.tsv")]
    lines += [("out", l.replace("docs/example_output/", "").replace("docs/img/example_triangle.png", "triangle.png"))
              for l in log2.split("\n")]
    lines += [("cmd", "$ grep -v -E '^#|pop[BD]' hybrid_index.tsv | column -t")]
    lines += [("out", l) for l in aligned(os.path.join(ROOT, HI)).split("\n") if "popB" not in l and "popD" not in l]
    screenshot(lines, "screenshot_hybrid_index.png", "hybrid-index")


if __name__ == "__main__":
    os.makedirs(IMG, exist_ok=True)
    schematic()
    screenshots()
    print("figures written to", IMG)
