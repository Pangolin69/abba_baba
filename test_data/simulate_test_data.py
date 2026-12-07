#!/usr/bin/env python3
"""Simulate the test data set of abba_baba.py with msprime (Baumdicker et al. 2022).

Species tree (((popA, popB), popC), popD), Outgroup, every population with Ne = 10,000.
Split times in generations: popA-popB 10,000; (popA, popB)-popC 25,000; with popD 40,000;
with the Outgroup 100,000. A single pulse of gene flow 2,000 generations ago replaced 15% of the
popB gene pool with popC genomes (true admixture proportion f = 0.15).

Twenty contigs of 500 kb are simulated with mutation and recombination rates of 1e-8 per base
and generation. Eight hybrids between popA (parent 1) and popC (parent 2) are then assembled from
haplotypes of additional popA and popC individuals that are not in the reference groups: two F1,
two F2, two first backcrosses to popA (BC1_A) and two to popC (BC1_C). A recombinant gamete of an
F1 carries one crossover per contig at a uniform random position.

Usage: python simulate_test_data.py   (writes simulated.vcf.gz, sets.txt, sets_species.txt and
trios.txt next to this script; needs msprime >= 1.0 and numpy)
"""
import gzip
import os

import msprime
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SEED, NE, L, NCONTIG, MU, RHO = 20261208, 10_000, 500_000, 20, 1e-8, 1e-8
N_REF = {"popA": 6, "popB": 6, "popC": 6, "popD": 6, "Outgroup": 3}
N_SPARE = {"popA": 6, "popC": 6}               # extra individuals whose genomes build the hybrids


def demography():
    d = msprime.Demography()
    for p in ["popA", "popB", "popC", "popD", "Outgroup", "AB", "ABC", "ABCD", "ROOT"]:
        d.add_population(name=p, initial_size=NE)
    d.add_mass_migration(time=2_000, source="popB", dest="popC", proportion=0.15)  # popC -> popB, forwards
    d.add_population_split(time=10_000, derived=["popA", "popB"], ancestral="AB")
    d.add_population_split(time=25_000, derived=["AB", "popC"], ancestral="ABC")
    d.add_population_split(time=40_000, derived=["ABC", "popD"], ancestral="ABCD")
    d.add_population_split(time=100_000, derived=["ABCD", "Outgroup"], ancestral="ROOT")
    d.sort_events()
    return d


def main():
    rng = np.random.default_rng(SEED)
    samples = {p: N_REF[p] + N_SPARE.get(p, 0) for p in N_REF}
    contigs = []
    for c in range(NCONTIG):
        ts = msprime.sim_ancestry(samples=samples, demography=demography(), sequence_length=L,
                                  recombination_rate=RHO, random_seed=SEED + c)
        ts = msprime.sim_mutations(ts, rate=MU, model=msprime.BinaryMutationModel(), random_seed=SEED + c)
        H = ts.genotype_matrix()                              # sites x haplotypes, 0 = ancestral
        pos = np.array([int(s.position) + 1 for s in ts.sites()])
        keep = np.r_[True, np.diff(pos) > 0]                  # one record per position
        H, pos = H[keep], pos[keep]
        poly = (H.min(1) == 0) & (H.max(1) == 1)
        contigs.append((f"contig{c + 1:02d}", pos[poly], H[poly]))
        pops = [ts.population(ts.node(n).population).metadata["name"] for n in ts.samples()]

    # haplotype columns per population, in sample order (two per diploid individual)
    cols = {p: [i for i, q in enumerate(pops) if q == p] for p in N_REF}
    ref = {p: cols[p][: 2 * N_REF[p]] for p in N_REF}
    spare = {p: cols[p][2 * N_REF[p]:] for p in N_SPARE}
    a_pool, c_pool = list(spare["popA"]), list(spare["popC"])

    def gamete(pos, ha, hc, H):
        """Recombinant haplotype of an F1 carrying haplotypes ha (popA) and hc (popC):
        one crossover at a uniform random position of the contig."""
        x = rng.integers(1, L + 1)
        left, right = (ha, hc) if rng.random() < 0.5 else (hc, ha)
        return np.where(pos < x, H[:, left], H[:, right])

    # recipes: each hybrid is two haplotypes, either a pure haplotype or a recombinant (a, c) pair
    plan = {"F1": [], "F2": [], "BC1_A": [], "BC1_C": []}
    for i in range(2):
        plan["F1"].append((("A", a_pool.pop()), ("C", c_pool.pop())))
        plan["F2"].append((("R", a_pool.pop(), c_pool.pop()), ("R", a_pool.pop(), c_pool.pop())))
        plan["BC1_A"].append((("A", a_pool.pop()), ("R", a_pool.pop(), c_pool.pop())))
        plan["BC1_C"].append((("C", c_pool.pop()), ("R", a_pool.pop(), c_pool.pop())))

    names, groups = [], []
    for p in N_REF:
        for i in range(N_REF[p]):
            names.append(f"{p}_{i + 1:02d}"); groups.append(p)
    for cls, recipes in plan.items():
        for i in range(len(recipes)):
            names.append(f"{cls}_{i + 1:02d}"); groups.append(cls)

    vcf = os.path.join(HERE, "simulated.vcf.gz")
    n_snp = 0
    with gzip.open(vcf, "wt") as f:
        f.write("##fileformat=VCFv4.2\n##source=abba_baba simulate_test_data.py (msprime)\n")
        for name, _, _ in contigs:
            f.write(f"##contig=<ID={name},length={L}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for name, pos, H in contigs:
            haps = []
            for p in N_REF:
                haps += [H[:, j] for j in ref[p]]
            for cls, recipes in plan.items():
                for r in recipes:
                    for part in r:
                        if part[0] in ("A", "C"):
                            haps.append(H[:, part[1]])
                        else:
                            haps.append(gamete(pos, part[1], part[2], H))
            M = np.column_stack(haps)                           # sites x (2 * samples)
            for k in range(len(pos)):
                g = M[k]
                gts = "\t".join(f"{g[2 * j]}/{g[2 * j + 1]}" for j in range(len(names)))
                f.write(f"{name}\t{pos[k]}\t.\tA\tG\t.\tPASS\t.\tGT\t{gts}\n")
            n_snp += len(pos)

    with open(os.path.join(HERE, "sets.txt"), "w") as f:
        f.writelines(f"{n}\t{g}\n" for n, g in zip(names, groups))
    with open(os.path.join(HERE, "sets_species.txt"), "w") as f:
        f.writelines(f"{n}\t{g if g.startswith(('pop', 'Out')) else 'xxx'}\n" for n, g in zip(names, groups))
    with open(os.path.join(HERE, "trios.txt"), "w") as f:
        f.write("# P1\tP2\tP3\n"
                "popA\tpopB\tpopC\n"     # true introgression popC -> popB, f = 0.15
                "popA\tpopB\tpopD\n"     # control, no introgression
                "popA\tF1\tpopC\n"       # hybrids tested as P2
                "popA\tBC1_A\tpopC\n"
                "popA\tF2\tpopC\n")
    print(f"wrote {vcf}: {n_snp} SNPs, {len(names)} samples")


if __name__ == "__main__":
    main()
