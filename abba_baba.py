#!/usr/bin/env python3
"""abba_baba.py: ABBA-BABA tests (Patterson's D, f4-ratio) and a hybrid index from a VCF.

Author: Peter Poczai, Finnish Museum of Natural History (LUOMUS), University of Helsinki
License: MIT
Version: see __version__ below. Run `python abba_baba.py -h` for help.
"""
import argparse
import csv
import gzip
import itertools
import math
import os
import random
import re
import sys
import warnings

import numpy as np

__version__ = "1.1.0"
__author__ = "Peter Poczai, University of Helsinki"

BANNER = r"""
  **** ABBA_BABA.PY V{v} ****  PATTERSON'S D, F4-RATIO AND HYBRID INDEX
  - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  P. POCZAI, UNIVERSITY OF HELSINKI          READY.
""".format(v=__version__)

OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442"]
PALETTES = {
    "okabe-ito": OKABE_ITO,
    "c64": ["#40318D", "#7869C4", "#9AD284", "#C46C71", "#D5DF7C", "#75CEC8", "#8E5029", "#000000"],
    "grey": ["#000000", "#555555", "#888888", "#AAAAAA", "#333333", "#777777"],
}


def log(msg, quiet=False):
    if not quiet:
        print(msg, file=sys.stderr)


# ======================================================================== input
def read_sets(path, ignore="xxx"):
    """SETS file: sample name and group, separated by white space. Group `ignore` is dropped."""
    groups = {}
    with open(path) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                sys.exit(f"{path}, line {n}: expected two columns, sample and group")
            sample, group = parts[:2]
            if group != ignore:
                groups.setdefault(group, []).append(sample)
    if not groups:
        sys.exit(f"{path}: no samples assigned to groups")
    return groups


def read_vcf(path, keep, quiet=False):
    """Read biallelic SNPs from a VCF (plain or gzipped).

    Returns the retained sample names, the chromosome of every SNP, and a SNP x sample matrix
    holding each genotype's ALT allele frequency (number of ALT copies divided by the number of
    called alleles: 0, 0.5 or 1 for diploids, quarters for tetraploids, 0 or 1 for haploids;
    NaN where the genotype is missing).
    """
    opener = gzip.open if path.endswith(".gz") else open
    names, cols, rows, chrom, skipped = None, None, [], [], 0
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            t = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                allnames = t[9:]
                cols = [i for i, n in enumerate(allnames) if n in keep]
                names = [allnames[i] for i in cols]
                missing = set(keep) - set(names)
                if missing:
                    sys.exit("samples in the SETS file but not in the VCF: " + ", ".join(sorted(missing)))
                continue
            if names is None:
                sys.exit(f"{path}: no #CHROM header line before the first record")
            if "," in t[4] or len(t[3]) != 1 or len(t[4]) != 1 or t[4] in (".", "*"):
                skipped += 1
                continue
            gi = t[8].split(":").index("GT")
            g = []
            for i in cols:
                alleles = re.split(r"[/|]", t[9 + i].split(":")[gi])
                if "." in alleles or alleles == [""]:
                    g.append(np.nan)
                else:
                    g.append(sum(a != "0" for a in alleles) / len(alleles))
            rows.append(g)
            chrom.append(t[0])
    if skipped:
        log(f"skipped {skipped} records that are not biallelic SNPs", quiet)
    if not rows:
        sys.exit(f"{path}: no biallelic SNPs found")
    return names, np.array(rows, dtype=float), np.array(chrom)


def freq(G, names, members):
    """Mean ALT allele frequency of a group per SNP; NaN where no member is called."""
    idx = [names.index(m) for m in members]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(G[:, idx], axis=1)


# ======================================================================== D statistics
def patterns(p1, p2, p3, po):
    """Expected ABBA, BABA and BBAA counts per site from allele frequencies (Dsuite Dtrios)."""
    abba = (1 - p1) * p2 * p3 * (1 - po) + p1 * (1 - p2) * (1 - p3) * po
    baba = p1 * (1 - p2) * p3 * (1 - po) + (1 - p1) * p2 * (1 - p3) * po
    bbaa = p1 * p2 * (1 - p3) * (1 - po) + (1 - p1) * (1 - p2) * p3 * po
    return abba, baba, bbaa


def block_ids(ok, chrom, blocks, block_by):
    """Assign every usable site to a block for the standard error."""
    N = len(ok)
    if block_by == "records":                       # k blocks of equal numbers of VCF records
        return np.minimum(np.arange(N) * blocks // N, blocks - 1)[ok]
    if block_by == "sites":                         # k blocks of equal numbers of usable sites
        n = int(ok.sum())
        return np.minimum(np.arange(n) * blocks // max(n, 1), blocks - 1)
    if block_by == "chrom":                         # one block per CHROM (contig, locus, chromosome)
        _, inv = np.unique(chrom, return_inverse=True)
        return inv[ok]
    raise ValueError(block_by)


def standard_error(abba, baba, blk, method):
    ids = np.unique(blk)
    if method == "jackknife":                       # delete-one block jackknife
        A, B = abba.sum(), baba.sum()
        Dj = []
        for i in ids:
            m = blk == i
            a, b = A - abba[m].sum(), B - baba[m].sum()
            if a + b > 0:
                Dj.append((a - b) / (a + b))
        Dj = np.array(Dj); n = len(Dj)
        return math.sqrt((n - 1) / n * np.sum((Dj - Dj.mean()) ** 2)) if n > 1 else float("nan")
    if method == "chunks":                          # spread of D among blocks analysed separately
        Dc = []
        for i in ids:
            m = blk == i
            a, b = abba[m].sum(), baba[m].sum()
            if a + b > 0:
                Dc.append((a - b) / (a + b))
        Dc = np.array(Dc)
        return Dc.std(ddof=1) / math.sqrt(len(Dc)) if len(Dc) > 1 else float("nan")
    raise ValueError(method)


def f4_ratio(f, ok, P3, G, names, reps=1, seed=1):
    """f4-ratio after Patterson et al. (2012) as implemented in Dsuite: P3 is split at random into
    halves a and b, f = S(P1, P2; P3a, O) / S(P1, P3b; P3a, O). Returns mean and SD over `reps` splits."""
    if len(P3) < 2:
        return float("nan"), float("nan")
    vals = []
    for r in range(reps):
        m3 = list(P3); random.Random(seed + r).shuffle(m3)
        a3, b3 = m3[: len(m3) // 2], m3[len(m3) // 2:]
        fa, fb = freq(G, names, a3), freq(G, names, b3)
        ok2 = ok & ~np.isnan(fa) & ~np.isnan(fb)
        q1, q2, qO = f[0][ok2], f[1][ok2], f[3][ok2]
        an, bn, _ = patterns(q1, q2, fa[ok2], qO)
        ad, bd, _ = patterns(q1, fb[ok2], fa[ok2], qO)
        den = np.sum(ad - bd)
        vals.append(float(np.sum(an - bn) / den) if den != 0 else float("nan"))
    vals = np.array(vals)
    return float(np.nanmean(vals)), (float(np.nanstd(vals, ddof=1)) if reps > 1 else float("nan"))


def dstat(G, chrom, names, P1, P2, P3, O, blocks=20, block_by="records", se_method="jackknife",
          f4_reps=1, seed=1):
    f = [freq(G, names, m) for m in (P1, P2, P3, O)]
    ok = np.all([~np.isnan(x) for x in f], axis=0)          # every group has at least one call
    abba, baba, bbaa = patterns(*[x[ok] for x in f])
    A, B = abba.sum(), baba.sum()
    D = (A - B) / (A + B) if A + B > 0 else float("nan")
    se = standard_error(abba, baba, block_ids(ok, chrom, blocks, block_by), se_method)
    Z = abs(D) / se if se > 0 else float("nan")
    p = math.erfc(Z / math.sqrt(2)) if not math.isnan(Z) else float("nan")
    f4, f4sd = f4_ratio(f, ok, P3, G, names, f4_reps, seed)
    return dict(D=D, SE=se, Z=Z, p=p, f4_ratio=f4, f4_ratio_sd=f4sd,
                BBAA=bbaa.sum(), ABBA=A, BABA=B, sites=int(ok.sum()))


def bbaa_order(G, chrom, names, groups, trio, outgroup, **kw):
    """Arrange a trio as Dsuite's BBAA output does: P1 and P2 are the pair sharing the most BBAA, D >= 0."""
    best = None
    a, b, c = trio
    for P1, P2, P3 in ((a, b, c), (a, c, b), (b, c, a)):
        r = dstat(G, chrom, names, groups[P1], groups[P2], groups[P3], groups[outgroup], **kw)
        if best is None or r["BBAA"] > best[1]["BBAA"]:
            best = ((P1, P2, P3), r)
    (P1, P2, P3), r = best
    if r["D"] < 0:
        P1, P2 = P2, P1
        r = dstat(G, chrom, names, groups[P1], groups[P2], groups[P3], groups[outgroup], **kw)
    return (P1, P2, P3), r


def adjust_p(p, method):
    p = np.asarray(p, dtype=float); n = int(np.sum(~np.isnan(p)))
    if method == "none" or n == 0:
        return p
    out = np.full_like(p, np.nan); idx = np.where(~np.isnan(p))[0]; q = p[idx]
    order = np.argsort(q)
    if method == "bonferroni":
        adj = np.minimum(q * n, 1)
    elif method == "holm":
        tmp = np.maximum.accumulate((n - np.arange(n)) * q[order])
        adj = np.empty(n); adj[order] = np.minimum(tmp, 1)
    elif method == "fdr":                            # Benjamini and Hochberg (1995)
        tmp = q[order] * n / (np.arange(n) + 1)
        tmp = np.minimum.accumulate(tmp[::-1])[::-1]
        adj = np.empty(n); adj[order] = np.minimum(tmp, 1)
    else:
        raise ValueError(method)
    out[idx] = adj
    return out


def cmd_dtrios(a):
    resolve_legacy(a, ["input", "sets"])
    groups = read_sets(a.sets, a.ignore_group)
    if a.outgroup not in groups:
        sys.exit(f"the SETS file needs a group called {a.outgroup} (change it with --outgroup)")
    names, G, chrom = read_vcf(a.input, {s for v in groups.values() for s in v}, a.quiet)
    log(f"{G.shape[0]} biallelic SNPs, {len(names)} samples in {len(groups)} groups", a.quiet)
    kw = dict(blocks=a.blocks, block_by=a.block_by, se_method=a.se, f4_reps=a.f4_reps, seed=a.seed)
    if a.block_by == "chrom":
        log(f"standard error from {len(np.unique(chrom))} blocks, one per CHROM", a.quiet)

    trios = list(a.trio or [])
    if a.trios:
        with open(a.trios) as f:
            trios += [tuple(l.split()[:3]) for l in f if l.strip() and not l.startswith("#")]
    rows = []
    if trios:
        for t in trios:
            for g in t:
                if g not in groups:
                    sys.exit(f"group {g} of trio {' '.join(t)} is not in the SETS file")
            r = dstat(G, chrom, names, groups[t[0]], groups[t[1]], groups[t[2]], groups[a.outgroup], **kw)
            rows.append(dict(P1=t[0], P2=t[1], P3=t[2], **r))
    else:
        ingroups = sorted(g for g in groups if g != a.outgroup)
        if len(ingroups) < 3:
            sys.exit("at least three groups besides the outgroup are needed")
        for trio in itertools.combinations(ingroups, 3):
            t, r = bbaa_order(G, chrom, names, groups, trio, a.outgroup, **kw)
            rows.append(dict(P1=t[0], P2=t[1], P3=t[2], **r))
    if a.adjust != "none":
        for r, q in zip(rows, adjust_p([r["p"] for r in rows], a.adjust)):
            r["p_adj"] = q
    for r in rows:
        if r["ABBA"] + r["BABA"] < a.min_informative:
            log(f"warning: {r['P1']} {r['P2']} {r['P3']} rests on ABBA + BABA = "
                f"{r['ABBA'] + r['BABA']:.1f} informative sites; treat it with caution", a.quiet)

    cols = ["P1", "P2", "P3", "D", "SE", "Z", "p"] + (["p_adj"] if a.adjust != "none" else []) + \
           ["f4_ratio", "f4_ratio_sd", "BBAA", "ABBA", "BABA", "sites"]
    out = open(a.output, "w") if a.output else sys.stdout
    print(f"# abba_baba.py {__version__} dtrios; outgroup={a.outgroup}; se={a.se}; block_by={a.block_by}; "
          f"blocks={a.blocks}; adjust={a.adjust}; f4_reps={a.f4_reps}; seed={a.seed}", file=out)
    print("\t".join(cols), file=out)
    for r in rows:
        print("\t".join(str(r[c]) if c in ("P1", "P2", "P3", "sites") else f"{r[c]:.6g}" for c in cols), file=out)
    if a.output:
        out.close()
        log(f"wrote {len(rows)} trios to {a.output}", a.quiet)
    if a.plot:
        plot_dstats(rows, a)


# ======================================================================== hybrid index
def hybrid_index(G, names, P1, P2, min_called1=2, min_called2=4, min_diff=1.0):
    """Ancestry-informative markers (AIMs) between parental groups P1 and P2, and per sample the
    proportion of P2 alleles at them (hybrid index) and the share of them at which it is
    heterozygous (interspecific heterozygosity)."""
    f1, f2 = freq(G, names, P1), freq(G, names, P2)
    n1 = (~np.isnan(G[:, [names.index(s) for s in P1]])).sum(1)
    n2 = (~np.isnan(G[:, [names.index(s) for s in P2]])).sum(1)
    with np.errstate(invalid="ignore"):
        aim = (n1 >= min_called1) & (n2 >= min_called2) & (np.abs(f1 - f2) >= min_diff - 1e-9)
    p2_is_alt = f2[aim] > f1[aim]                  # orient each AIM so that dose 1 = P2 allele
    return aim, p2_is_alt, f1, f2


def score_sample(x, p2_is_alt):
    ok = ~np.isnan(x)
    if not ok.any():
        return 0, float("nan"), float("nan")
    dose = np.where(p2_is_alt[ok], x[ok], 1 - x[ok])
    het = (x[ok] > 0) & (x[ok] < 1)
    return int(ok.sum()), float(dose.mean()), float(het.mean())


def cmd_hybrid_index(a):
    resolve_legacy(a, ["input", "sets"])
    groups = read_sets(a.sets, a.ignore_group)
    for p in (a.parent1, a.parent2):
        if p not in groups:
            sys.exit(f"parental group {p} is not in the SETS file")
    names, G, chrom = read_vcf(a.input, {s for v in groups.values() for s in v}, a.quiet)
    aim, p2_is_alt, f1, f2 = hybrid_index(G, names, groups[a.parent1], groups[a.parent2],
                                          a.min_called1, a.min_called2, a.min_diff)
    kind = "fixed differences" if a.min_diff >= 1 else f"AIMs with allele frequency difference >= {a.min_diff}"
    log(f"{int(aim.sum())} {kind} between {a.parent1} (>= {a.min_called1} called) "
        f"and {a.parent2} (>= {a.min_called2} called)", a.quiet)
    if aim.sum() == 0:
        sys.exit("no ancestry-informative markers; lower --min-diff or --min-called1/--min-called2")
    show = a.groups.split(",") if a.groups else [g for g in groups if g not in a.exclude.split(",")]
    rows = []
    for g in show:
        if g not in groups:
            sys.exit(f"group {g} is not in the SETS file")
        for s in groups[g]:
            n, hi, het = score_sample(G[aim, names.index(s)], p2_is_alt)
            rows.append(dict(sample=s, group=g, aims_called=n, hybrid_index=hi, interspecific_heterozygosity=het))
    out = open(a.output, "w") if a.output else sys.stdout
    print(f"# abba_baba.py {__version__} hybrid-index; parent1={a.parent1}; parent2={a.parent2}; "
          f"aims={int(aim.sum())}; min_diff={a.min_diff}; min_called1={a.min_called1}; min_called2={a.min_called2}", file=out)
    print("sample\tgroup\taims_called\thybrid_index\tinterspecific_heterozygosity", file=out)
    for r in rows:
        print(f"{r['sample']}\t{r['group']}\t{r['aims_called']}\t{r['hybrid_index']:.4f}\t"
              f"{r['interspecific_heterozygosity']:.4f}", file=out)
    if a.output:
        out.close()
        log(f"wrote {len(rows)} samples to {a.output}", a.quiet)
    if a.sites_out:
        pos = read_positions(a.input)
        with open(a.sites_out, "w") as s:
            print(f"CHROM\tPOS\tfreq_ALT_{a.parent1}\tfreq_ALT_{a.parent2}\tP2_allele", file=s)
            for i, j in enumerate(np.where(aim)[0]):
                print(f"{pos[j][0]}\t{pos[j][1]}\t{f1[j]:.3f}\t{f2[j]:.3f}\t{'ALT' if p2_is_alt[i] else 'REF'}", file=s)
        log(f"wrote {int(aim.sum())} AIMs to {a.sites_out}", a.quiet)
    if a.plot:
        a.parents = (a.parent1, a.parent2)
        plot_triangle(rows, a)


def read_positions(path):
    opener = gzip.open if path.endswith(".gz") else open
    pos = []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.split("\t", 5)
            if "," in t[4] or len(t[3]) != 1 or len(t[4]) != 1 or t[4] in (".", "*"):
                continue
            pos.append((t[0], t[1]))
    return pos


# ======================================================================== plotting
def italicise(label):
    """Turn *text* into matplotlib italics, so that species names can be set in italics."""
    def rep(m):
        return r"$\it{" + m.group(1).replace(" ", r"\ ") + "}$"
    return re.sub(r"\*([^*]+)\*", rep, label)


def read_labels(path):
    labels = {}
    if path:
        with open(path) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    k, v = line.rstrip("\n").split("\t", 1)
                    labels[k] = v
    return labels


def setup_matplotlib(a):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("plotting needs matplotlib: pip install matplotlib")
    if a.style:
        plt.style.use(a.style)
    plt.rcParams.update({"font.family": a.font, "font.size": a.font_size, "axes.titlesize": a.font_size + 1,
                         "svg.fonttype": "none", "pdf.fonttype": 42})
    return plt


def colour_list(a, n):
    if a.colors:
        c = [x for x in a.colors.split(",") if "=" not in x]
        if c:
            return (c * n)[:n]
    pal = PALETTES.get(a.palette)
    if pal is None:
        import matplotlib
        cmap = matplotlib.colormaps[a.palette]
        return [cmap(i / max(n - 1, 1)) for i in range(n)]
    return (pal * n)[:n]


def named_colours(a):
    return dict(x.split("=", 1) for x in (a.colors or "").split(",") if "=" in x)


def plot_dstats(rows, a):
    plt = setup_matplotlib(a)
    labels = read_labels(a.labels)
    lab = lambda g: italicise(labels.get(g, g))
    rows = list(rows)
    if a.sort == "D":
        rows.sort(key=lambda r: r["D"])
    elif a.sort == "Z":
        rows.sort(key=lambda r: r["Z"])
    n = len(rows)
    fig, ax = plt.subplots(figsize=(a.width or 7, a.height or max(2.2, 0.45 * n + 1.2)))
    pcol = "p_adj" if rows and "p_adj" in rows[0] else "p"
    for i, r in enumerate(rows[::-1]):
        sig = r[pcol] < a.alpha
        col = a.color_sig if sig else a.color_ns
        ci = 1.96 * r["SE"]
        ax.errorbar(r["D"], i, xerr=ci, fmt="o", color=col, ecolor=col, elinewidth=1.4, capsize=3,
                    markersize=a.marker_size)
        if a.annotate_f4 and not math.isnan(r["f4_ratio"]):
            ax.annotate(f"f4 = {r['f4_ratio']:.2f}", (r["D"] + ci, i), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=a.font_size - 2, color=col)
    ax.axvline(0, color="0.4", lw=0.8, ls="--")
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{lab(r['P1'])}, {lab(r['P2'])}, {lab(r['P3'])}" for r in rows[::-1]])
    ax.set_xlabel("Patterson's D (95% CI)")
    ax.set_ylabel("Trio (P1, P2, P3)")
    if not a.no_grid:
        ax.grid(axis="x", color="0.9", lw=0.6)
        ax.set_axisbelow(True)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=a.color_sig, label=f"{pcol} < {a.alpha}"),
                       Line2D([], [], marker="o", ls="", color=a.color_ns, label=f"{pcol} ≥ {a.alpha}")],
              loc=a.legend_loc, frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if a.title:
        ax.set_title(a.title)
    fig.tight_layout()
    fig.savefig(a.plot, dpi=a.dpi)
    log(f"wrote plot to {a.plot}", a.quiet)


def plot_triangle(rows, a):
    plt = setup_matplotlib(a)
    labels = read_labels(a.labels)
    lab = lambda g: italicise(labels.get(g, g))
    parents = getattr(a, "parents", (None, None))
    fig, ax = plt.subplots(figsize=(a.width or 6, a.height or 5))
    ax.plot([0, 0.5, 1], [0, 1, 0], color="0.55", lw=1)
    ax.plot([0, 1], [0, 0], color="0.55", lw=1)
    if not a.no_classes:
        # expected positions of parental and early-generation hybrid classes, with label offsets
        cls = [("P1", 0, 0, 0, -16, "center"), ("P2", 1, 0, 0, -16, "center"), ("F1", 0.5, 1, 0, 11, "center"),
               ("F2", 0.5, 0.5, -13, -3, "right"), ("BC1 (P1)", 0.25, 0.5, -13, -3, "right"),
               ("BC1 (P2)", 0.75, 0.5, 13, -3, "left")]
        for name, x, y, dx, dy, ha in cls:
            ax.scatter(x, y, s=170, facecolor="none", edgecolor="0.6", lw=1, ls="--", zorder=1)
            ax.annotate(name, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                        fontsize=a.font_size - 2, color="0.45")
    groups = list(dict.fromkeys(r["group"] for r in rows))
    named = named_colours(a)
    cols = dict(zip(groups, colour_list(a, len(groups))))
    cols.update(named)
    for g in groups:
        rr = [r for r in rows if r["group"] == g]
        ax.scatter([r["hybrid_index"] for r in rr], [r["interspecific_heterozygosity"] for r in rr],
                   s=a.marker_size ** 2 * 1.5, color=cols[g], edgecolor="0.25", lw=0.4, label=lab(g), zorder=3)
    for r in rows:
        tested = r["group"] not in parents
        if a.annotate == "all" or (a.annotate == "tested" and tested):
            ax.annotate(lab(r["sample"]), (r["hybrid_index"], r["interspecific_heterozygosity"]), xytext=(6, 4),
                        textcoords="offset points", fontsize=a.font_size - 2)
    p1, p2 = (lab(parents[0]), lab(parents[1])) if parents[0] else ("parent 1", "parent 2")
    ax.set_xlabel(f"Hybrid index (proportion of {p2} alleles)")
    ax.set_ylabel("Interspecific heterozygosity")
    ax.set_xlim(-0.06, 1.06); ax.set_ylim(-0.1, 1.12)
    if not a.no_grid:
        ax.grid(color="0.92", lw=0.6); ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc=a.legend_loc, frameon=False)
    if a.title:
        ax.set_title(a.title)
    fig.tight_layout()
    fig.savefig(a.plot, dpi=a.dpi)
    log(f"wrote plot to {a.plot}", a.quiet)


def read_table(path):
    meta, lines = {}, []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                for kv in line[1:].split(";"):
                    if "=" in kv:
                        k, v = kv.strip().split("=", 1); meta[k.strip()] = v.strip()
            elif line.strip():
                lines.append(line)
    rows = list(csv.DictReader(lines, delimiter="\t"))
    for r in rows:
        for k, v in r.items():
            if k not in ("P1", "P2", "P3", "sample", "group"):
                try:
                    r[k] = float(v)
                except (TypeError, ValueError):
                    pass
    return meta, rows


def cmd_plot_dstats(a):
    _, rows = read_table(a.input)
    if not rows or "D" not in rows[0]:
        sys.exit(f"{a.input} does not look like dtrios output")
    a.plot = a.output
    plot_dstats(rows, a)


def cmd_plot_triangle(a):
    meta, rows = read_table(a.input)
    if not rows or "hybrid_index" not in rows[0]:
        sys.exit(f"{a.input} does not look like hybrid-index output")
    a.parents = (a.parent1 or meta.get("parent1"), a.parent2 or meta.get("parent2"))
    a.plot = a.output
    plot_triangle(rows, a)


# ======================================================================== command line
def resolve_legacy(a, fields):
    """Accept the version 1.0 positional form (VCF SETS) next to -i and -s."""
    for field, value in zip(fields, a.legacy or []):
        if getattr(a, field) is None:
            setattr(a, field, value)
    for field in fields:
        if getattr(a, field) is None:
            sys.exit(f"missing --{field}; see -h")


class Fmt(argparse.RawDescriptionHelpFormatter):
    """Keeps the layout of descriptions and examples, and shows defaults that are set."""
    def __init__(self, prog):
        super().__init__(prog, max_help_position=34, width=100)

    def _get_help_string(self, action):
        h = action.help or ""
        if action.default not in (None, False, argparse.SUPPRESS) and "default" not in h and action.option_strings:
            h += " (default: %(default)s)"
        return h


def add_input(p, sets=True):
    g = p.add_argument_group("input and output")
    g.add_argument("-i", "--input", metavar="VCF", help="VCF of SNPs, plain or gzipped (.vcf or .vcf.gz)")
    if sets:
        g.add_argument("-s", "--sets", metavar="FILE", help="two columns, sample and group (Dsuite SETS format)")
    g.add_argument("-o", "--output", metavar="FILE", help="tab-separated results (default: standard output)")
    g.add_argument("--ignore-group", default="xxx", metavar="NAME", help="samples in this group are left out")
    g.add_argument("-q", "--quiet", action="store_true", help="no progress messages")
    p.add_argument("legacy", nargs="*", help=argparse.SUPPRESS)
    return g


def add_plot_style(p, kind):
    g = p.add_argument_group("plot appearance")
    g.add_argument("--title", metavar="TEXT", help="plot title")
    g.add_argument("--font", metavar="NAME", default="DejaVu Sans", help="font family, e.g. Arial, Helvetica, 'Times New Roman'")
    g.add_argument("--font-size", type=float, default=10, metavar="PT", help="base font size in points")
    g.add_argument("--width", type=float, metavar="IN", help="figure width in inches (default: 7 for D, 6 for triangle)")
    g.add_argument("--height", type=float, metavar="IN", help="figure height in inches (default: scaled to content)")
    g.add_argument("--dpi", type=int, default=300, metavar="N", help="resolution of raster formats (png, tiff, jpg)")
    g.add_argument("--marker-size", type=float, default=7, metavar="PT", help="marker size in points")
    g.add_argument("--labels", metavar="FILE",
                   help="two tab-separated columns, name and display label; *text* is set in italics")
    g.add_argument("--style", metavar="NAME", help="a matplotlib style sheet, e.g. seaborn-v0_8-whitegrid or ggplot")
    g.add_argument("--no-grid", action="store_true", help="hide grid lines")
    g.add_argument("--legend-loc", default="best", metavar="LOC", help="legend position, e.g. 'upper left', 'lower right'")
    if kind == "d":
        g.add_argument("--color-sig", default="#D55E00", metavar="COLOR", help="colour of significant trios")
        g.add_argument("--color-ns", default="#7F7F7F", metavar="COLOR", help="colour of non-significant trios")
        g.add_argument("--alpha", type=float, default=0.05, metavar="A", help="significance level for colouring")
        g.add_argument("--sort", choices=["input", "D", "Z"], default="input", help="order of trios")
        g.add_argument("--annotate-f4", action="store_true", help="print the f4-ratio beside each trio")
    else:
        g.add_argument("--palette", default="okabe-ito", metavar="NAME",
                       help="okabe-ito, c64, grey, or any matplotlib colormap (viridis, tab10, ...)")
        g.add_argument("--colors", metavar="LIST",
                       help="comma-separated colours in group order, or group=colour pairs, e.g. popA=#0072B2,F1=red")
        g.add_argument("--annotate", choices=["none", "tested", "all"], default="none",
                       help="label samples: none, those outside the parental groups, or all")
        g.add_argument("--no-classes", action="store_true", help="hide the expected F1, F2 and backcross positions")


def build_parser():
    top = argparse.ArgumentParser(
        prog="abba_baba.py", formatter_class=Fmt,
        description=BANNER + """
Tests for introgression with Patterson's D and the f4-ratio, and classifies hybrids with a
hybrid index and interspecific heterozygosity, from a VCF and a file assigning samples to groups.""",
        epilog="""commands:
  dtrios         Patterson's D, standard error, Z, p and f4-ratio for trios (P1, P2, P3) and an outgroup
  hybrid-index   ancestry-informative markers between two parental groups; hybrid index and
                 interspecific heterozygosity for every sample
  plot-dstats    forest plot of D with 95% confidence intervals from dtrios output
  plot-triangle  triangle plot (hybrid index against heterozygosity) from hybrid-index output

Run `abba_baba.py COMMAND -h` for the options of each command.

quick start with the bundled test data:
  python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets.txt -t test_data/trios.txt -o D.tsv -p D.png
  python abba_baba.py hybrid-index -i test_data/simulated.vcf.gz -s test_data/sets.txt -1 popA -2 popC -o HI.tsv -p HI.png

Cite: Poczai P. (2026) abba_baba.py, version {v}. University of Helsinki. https://github.com/Pangolin69/abba_baba
""".format(v=__version__))
    top.add_argument("-v", "--version", action="version", version=f"abba_baba.py {__version__}")
    sub = top.add_subparsers(dest="cmd", metavar="COMMAND")

    # dtrios -------------------------------------------------------------------------------
    d = sub.add_parser("dtrios", aliases=["D"], formatter_class=Fmt,
                       help="Patterson's D and f4-ratio for trios",
                       description="""Patterson's D and the f4-ratio for trios of groups (P1, P2, P3) with an outgroup O.
P1 and P2 should be sister groups. D > 0 means that P2 shares more derived alleles with P3 than
P1 does (an excess of ABBA over BABA); D < 0 the reverse. Without --trios or --trio, every trio
of groups is tested and oriented as in Dsuite's BBAA output.""",
                       epilog="""examples:
  # the trios listed in a file, written to a table and drawn as a forest plot
  abba_baba.py dtrios -i data.vcf.gz -s sets.txt -t trios.txt -o D.tsv -p D.pdf

  # one trio given on the command line, loci (CHROM) as jackknife blocks, Holm-adjusted p values
  abba_baba.py dtrios -i data.vcf.gz -s sets.txt --trio popA popB popC --block-by chrom --adjust holm

  # every trio, f4-ratio averaged over 20 random splits of P3
  abba_baba.py dtrios -i data.vcf.gz -s sets.txt --f4-reps 20 -o all_trios.tsv""")
    io = add_input(d)
    g = d.add_argument_group("trios")
    g.add_argument("-t", "--trios", metavar="FILE", help="file with one trio per line: P1 P2 P3")
    g.add_argument("--trio", nargs=3, action="append", metavar=("P1", "P2", "P3"), help="a trio; may be repeated")
    g.add_argument("--outgroup", default="Outgroup", metavar="NAME", help="name of the outgroup in the SETS file")
    g = d.add_argument_group("statistics")
    g.add_argument("-k", "--blocks", type=int, default=20, metavar="N", help="number of blocks for the standard error")
    g.add_argument("--block-by", choices=["records", "sites", "chrom"], default="records",
                   help="blocks of equal numbers of VCF records, of usable sites, or one block per CHROM")
    g.add_argument("--se", choices=["jackknife", "chunks"], default="jackknife",
                   help="delete-one block jackknife, or SD of per-block D divided by sqrt(blocks)")
    g.add_argument("--adjust", choices=["none", "bonferroni", "holm", "fdr"], default="none",
                   help="correction of p values for the number of trios tested")
    g.add_argument("--f4-reps", type=int, default=1, metavar="N", help="random splits of P3 averaged for the f4-ratio")
    g.add_argument("--seed", type=int, default=1, metavar="N", help="random seed for splitting P3")
    g.add_argument("--min-informative", type=float, default=50, metavar="N",
                   help="warn when ABBA + BABA falls below this number")
    io.add_argument("-p", "--plot", metavar="FILE", help="also draw a forest plot (png, pdf, svg, tiff)")
    add_plot_style(d, "d")
    d.set_defaults(func=cmd_dtrios)

    # hybrid-index -------------------------------------------------------------------------
    h = sub.add_parser("hybrid-index", aliases=["hi"], formatter_class=Fmt,
                       help="hybrid index and interspecific heterozygosity",
                       description="""Finds ancestry-informative markers (AIMs) between two parental groups, by default
sites where they carry different fixed alleles, and reports for every sample its hybrid index
(proportion of parent-2 alleles at the AIMs: 0 = pure parent 1, 1 = pure parent 2) and its
interspecific heterozygosity (share of AIMs at which it carries one allele from each parent).
Leave the samples you want to test out of the two parental groups.""",
                       epilog="""examples:
  abba_baba.py hybrid-index -i data.vcf.gz -s sets.txt -1 popA -2 popC -o HI.tsv -p triangle.png

  # near-fixed markers (allele frequency difference >= 0.9), report only two groups, list the AIMs
  abba_baba.py hybrid-index -i data.vcf.gz -s sets.txt -1 popA -2 popC --min-diff 0.9 \\
      --groups hybrids,popB --sites-out aims.tsv""")
    io = add_input(h)
    g = h.add_argument_group("parental groups and markers")
    g.add_argument("-1", "--parent1", required=True, metavar="GROUP", help="parental group scored as 0")
    g.add_argument("-2", "--parent2", required=True, metavar="GROUP", help="parental group scored as 1")
    g.add_argument("--min-called1", type=int, default=2, metavar="N", help="called samples needed in parent 1 at an AIM")
    g.add_argument("--min-called2", type=int, default=4, metavar="N", help="called samples needed in parent 2 at an AIM")
    g.add_argument("--min-diff", type=float, default=1.0, metavar="X",
                   help="allele frequency difference between parents for an AIM (1 = fixed difference)")
    g.add_argument("--groups", metavar="LIST", help="comma-separated groups to report (default: all)")
    g.add_argument("--exclude", default="Outgroup", metavar="LIST", help="comma-separated groups not to report")
    g.add_argument("--sites-out", metavar="FILE", help="write the AIMs (CHROM, POS, parental frequencies)")
    io.add_argument("-p", "--plot", metavar="FILE", help="also draw a triangle plot (png, pdf, svg, tiff)")
    add_plot_style(h, "t")
    h.set_defaults(func=cmd_hybrid_index)

    # plots --------------------------------------------------------------------------------
    pd_ = sub.add_parser("plot-dstats", formatter_class=Fmt, help="forest plot from dtrios output",
                         description="Forest plot of D with 95% confidence intervals (D ± 1.96 SE) from a dtrios table.",
                         epilog="""example:
  abba_baba.py plot-dstats -i D.tsv -o D.pdf --labels labels.txt --font Arial --font-size 9 --sort D""")
    pd_.add_argument("-i", "--input", required=True, metavar="TSV", help="output of dtrios")
    pd_.add_argument("-o", "--output", required=True, metavar="FILE", help="plot file (png, pdf, svg, tiff)")
    pd_.add_argument("-q", "--quiet", action="store_true", help="no progress messages")
    add_plot_style(pd_, "d")
    pd_.set_defaults(func=cmd_plot_dstats)

    pt = sub.add_parser("plot-triangle", formatter_class=Fmt, help="triangle plot from hybrid-index output",
                        description="Triangle plot of interspecific heterozygosity against hybrid index.",
                        epilog="""example:
  abba_baba.py plot-triangle -i HI.tsv -o triangle.pdf --palette c64 --annotate all --font-size 11""")
    pt.add_argument("-i", "--input", required=True, metavar="TSV", help="output of hybrid-index")
    pt.add_argument("-o", "--output", required=True, metavar="FILE", help="plot file (png, pdf, svg, tiff)")
    pt.add_argument("-1", "--parent1", metavar="GROUP", help="parent 1 (default: read from the table header)")
    pt.add_argument("-2", "--parent2", metavar="GROUP", help="parent 2 (default: read from the table header)")
    pt.add_argument("-q", "--quiet", action="store_true", help="no progress messages")
    add_plot_style(pt, "t")
    pt.set_defaults(func=cmd_plot_triangle)
    return top


def main(argv=None):
    parser = build_parser()
    a = parser.parse_args(argv)
    if not getattr(a, "cmd", None):
        parser.print_help()
        return
    a.func(a)


if __name__ == "__main__":
    main()
