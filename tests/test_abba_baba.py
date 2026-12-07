"""Tests for abba_baba.py. Run from the repository root with: python -m pytest -q"""
import math
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import abba_baba as ab  # noqa: E402

VCF = os.path.join(ROOT, "test_data", "simulated.vcf.gz")
SETS = os.path.join(ROOT, "test_data", "sets.txt")


def test_site_patterns_fixed_alleles():
    # a single ABBA site: P1 ancestral, P2 and P3 derived, outgroup ancestral
    abba, baba, bbaa = ab.patterns(np.array([0.]), np.array([1.]), np.array([1.]), np.array([0.]))
    assert (abba[0], baba[0], bbaa[0]) == (1, 0, 0)
    abba, baba, bbaa = ab.patterns(np.array([1.]), np.array([0.]), np.array([1.]), np.array([0.]))
    assert (abba[0], baba[0], bbaa[0]) == (0, 1, 0)


def test_p_adjustment():
    p = [0.01, 0.04, 0.03]
    assert np.allclose(ab.adjust_p(p, "bonferroni"), [0.03, 0.12, 0.09])
    assert np.allclose(ab.adjust_p(p, "holm"), [0.03, 0.06, 0.06])
    assert np.allclose(ab.adjust_p(p, "fdr"), [0.03, 0.04, 0.04])


def test_ploidy_parsing(tmp_path):
    vcf = tmp_path / "t.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n"
                   "1\t5\t.\tA\tG\t.\t.\t.\tGT\t0/1\t0/0/1/1\t1\n1\t9\t.\tA\tG,T\t.\t.\t.\tGT\t0/1\t0/0\t./.\n")
    names, G, chrom = ab.read_vcf(str(vcf), {"a", "b", "c"}, quiet=True)
    assert G.shape == (1, 3) and np.allclose(G[0], [0.5, 0.5, 1.0])


def test_simulated_introgression_and_control():
    groups = ab.read_sets(SETS)
    names, G, chrom = ab.read_vcf(VCF, {s for v in groups.values() for s in v}, quiet=True)
    O = groups["Outgroup"]
    r = ab.dstat(G, chrom, names, groups["popA"], groups["popB"], groups["popC"], O, f4_reps=20)
    assert r["D"] > 0.2 and r["Z"] > 3                       # simulated popC -> popB gene flow
    assert abs(r["f4_ratio"] - 0.15) < 0.04                  # true admixture proportion 0.15
    c = ab.dstat(G, chrom, names, groups["popA"], groups["popB"], groups["popD"], O)
    assert c["Z"] < 3                                        # control trio without gene flow


def test_hybrid_classes():
    groups = ab.read_sets(SETS)
    names, G, chrom = ab.read_vcf(VCF, {s for v in groups.values() for s in v}, quiet=True)
    aim, p2alt, _, _ = ab.hybrid_index(G, names, groups["popA"], groups["popC"])
    expect = {"F1": (0.5, 1.0), "F2": (0.5, 0.5), "BC1_A": (0.25, 0.5), "BC1_C": (0.75, 0.5)}
    for cls, (h, het) in expect.items():
        for s in groups[cls]:
            _, hi, he = ab.score_sample(G[aim, names.index(s)], p2alt)
            # 20 contigs with one crossover each give wide sampling variance around the expectation
            assert abs(hi - h) < 0.15 and abs(he - het) < 0.15, (s, hi, he)


def test_command_line(tmp_path):
    out = tmp_path / "D.tsv"
    subprocess.run([sys.executable, os.path.join(ROOT, "abba_baba.py"), "dtrios", "-i", VCF, "-s", SETS,
                    "--trio", "popA", "popB", "popC", "-o", str(out), "-q"], check=True)
    meta, rows = ab.read_table(str(out))
    assert rows[0]["P3"] == "popC" and rows[0]["D"] > 0
