<p align="center">
  <img src="docs/img/logo.svg" alt="abba_baba.py" width="760">
</p>

<p align="center">
  <b>Patterson's D, the f<sub>4</sub>-ratio and a hybrid index from a VCF, in one small Python script</b><br>
  <a href="#installation">Installation</a> ·
  <a href="#quick-start">Quick start</a> ·
  <a href="#how-the-abba-baba-test-works">Theory</a> ·
  <a href="#the-hybrid-index-and-the-triangle-plot">Hybrid index</a> ·
  <a href="#command-reference">Commands</a> ·
  <a href="#how-to-cite">Citation</a>
</p>

<p align="center">
  <img alt="Python" src="https://img.shields.io/badge/python-%E2%89%A53.8-40318D">
  <img alt="Dependencies" src="https://img.shields.io/badge/dependencies-NumPy%20(%2B%20matplotlib)-7869C4">
  <img alt="License" src="https://img.shields.io/badge/license-MIT-9AD284">
  <img alt="Version" src="https://img.shields.io/badge/version-1.1.0-C46C71">
</p>

---

**abba_baba.py** asks two related questions of a set of genotyped samples. The first is whether two lineages have exchanged genes after they separated, which it answers with the ABBA-BABA test (Patterson's *D*) and estimates with the f<sub>4</sub>-ratio. The second is whether a particular individual is itself a recent hybrid, and if so of what kind, which it answers with a hybrid index and interspecific heterozygosity displayed as a triangle plot. Both analyses start from the same two files, a VCF of SNP genotypes and a table that assigns samples to groups, and both produce plain tab-separated tables and figures ready for publication.

The script was written by Peter Poczai (Finnish Museum of Natural History LUOMUS, University of Helsinki) for a phylogenomic study of wild potatoes, where it replaced [Dsuite](https://github.com/millanek/Dsuite) ([Malinsky et al. 2021](https://doi.org/10.1111/1755-0998.13265)) for a small target capture data set and added the hybrid classification that Dsuite does not offer. Its D values and ABBA and BABA counts reproduce those of Dsuite Dtrios to six decimal places on the same input.

## Contents

1. [What the script does](#what-the-script-does)
2. [Installation](#installation)
3. [Quick start](#quick-start)
4. [Input files](#input-files)
5. [How the ABBA-BABA test works](#how-the-abba-baba-test-works)
6. [The f<sub>4</sub>-ratio](#the-f4-ratio)
7. [Standard errors, Z scores and p values](#standard-errors-z-scores-and-p-values)
8. [The hybrid index and the triangle plot](#the-hybrid-index-and-the-triangle-plot)
9. [Tutorial on simulated data with a known history](#tutorial-on-simulated-data-with-a-known-history)
10. [Command reference](#command-reference)
11. [Output files](#output-files)
12. [Customizing the figures](#customizing-the-figures)
13. [How abba_baba.py differs from Dsuite and other tools](#how-abba_babapy-differs-from-dsuite-and-other-tools)
14. [Good practice and common pitfalls](#good-practice-and-common-pitfalls)
15. [Testing and reproducing the figures](#testing-and-reproducing-the-figures)
16. [How to cite](#how-to-cite)
17. [License, contact and acknowledgments](#license-contact-and-acknowledgments)
18. [References](#references)

## What the script does

The script has four commands, each with its own help page (`-h`).

| Command | Short form | What it computes | Main output |
|---|---|---|---|
| `dtrios` | `D` | Patterson's *D*, its standard error, Z score and p value, and the f<sub>4</sub>-ratio, for trios of groups (P1, P2, P3) and an outgroup | table, forest plot |
| `hybrid-index` | `hi` | ancestry-informative markers between two parental groups, and for every sample its hybrid index and interspecific heterozygosity | table, triangle plot, list of markers |
| `plot-dstats` | | a forest plot of *D* redrawn from a `dtrios` table | figure |
| `plot-triangle` | | a triangle plot redrawn from a `hybrid-index` table | figure |

<p align="center"><img src="docs/img/screenshot_help.png" alt="The help page of abba_baba.py" width="780"></p>

## Installation

The script needs Python 3.8 or later and [NumPy](https://numpy.org) ([Harris et al. 2020](https://doi.org/10.1038/s41586-020-2649-2)). The plotting options also need [matplotlib](https://matplotlib.org) ([Hunter 2007](https://doi.org/10.1109/MCSE.2007.55)), and the test suite needs pytest. Nothing has to be compiled, so the script runs unchanged on Linux, macOS, Windows and on computing clusters such as CSC's Puhti, Mahti and Roihu.

**With pip**

```bash
git clone https://github.com/Pangolin69/abba_baba.git
cd abba_baba
python -m pip install -r requirements.txt
python abba_baba.py --version
```

**With conda or mamba**

```bash
git clone https://github.com/Pangolin69/abba_baba.git
cd abba_baba
conda env create -f environment.yml
conda activate abba_baba
python abba_baba.py --version
```

**On a cluster without internet access for pip**, copy the single file `abba_baba.py` to the cluster and load a Python module that already provides NumPy and matplotlib (on CSC machines, for example, `module load python-data`). The script itself installs nothing.

To call it from any folder, make it executable and put it on your `PATH`.

```bash
chmod +x abba_baba.py
mkdir -p ~/bin && cp abba_baba.py ~/bin/
abba_baba.py -h
```

## Quick start

The repository contains a small simulated data set with a known answer (see [the tutorial](#tutorial-on-simulated-data-with-a-known-history)). Two commands reproduce every table and figure shown in this manual.

```bash
# introgression tests for the trios listed in test_data/trios.txt
python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets.txt \
    -t test_data/trios.txt --f4-reps 20 -o D.tsv -p D.png --annotate-f4

# hybrid index of every sample between parental groups popA and popC
python abba_baba.py hybrid-index -i test_data/simulated.vcf.gz -s test_data/sets.txt \
    -1 popA -2 popC -o hybrid_index.tsv -p triangle.png --sites-out aims.tsv
```

The same commands are collected in `run_example.sh`. Each run takes a few seconds on a laptop.

## Input files

### The VCF (`-i`)

Any VCF that holds biallelic SNPs with a `GT` field, plain text or compressed with gzip or bgzip (`.vcf.gz`). Multiallelic sites, indels and records without an alternative allele are skipped, and the number skipped is reported. Genotypes may be unphased (`0/1`) or phased (`0|1`) and of any ploidy, so that haploid (`1`), diploid (`0/1`) and tetraploid (`0/0/1/1`) calls are all read as the proportion of alternative alleles in the genotype. Missing genotypes (`./.`) are simply left out of the group frequencies. Samples present in the VCF but absent from the sets file are ignored, so one VCF can serve many analyses.

A common way to prepare the file is

```bash
bcftools view -m2 -M2 -v snps -Oz -o snps.vcf.gz all_sites.vcf.gz
```

after whatever quality filtering suits your data (depth, genotype quality and missing data). A minor allele frequency filter is not needed for the statistics, but it does no harm.

### The sets file (`-s`)

Two columns separated by spaces or tabs, the sample name exactly as it appears in the VCF header, and the name of its group. This is the SETS format of Dsuite, so existing files can be reused unchanged. The `dtrios` command needs one group called `Outgroup` (another name can be given with `--outgroup`), and samples placed in the group `xxx` are left out of every analysis (another name can be given with `--ignore-group`). Lines starting with `#` are comments.

```text
popA_01     popA
popA_02     popA
popC_01     popC
Outg_01     Outgroup
F1_01       F1
bad_sample  xxx
```

A group may consist of a single individual. This is how one tests whether a particular accession carries foreign ancestry (see trios 3 to 5 in the example).

### The trios file (`-t`, optional)

One trio per line, `P1 P2 P3`, naming groups of the sets file, with P1 and P2 sister groups in the species tree. Single trios can also be given on the command line with `--trio P1 P2 P3`, which may be repeated. Without any trios, every combination of three groups is tested and arranged as in Dsuite's `_BBAA.txt` output (P1 and P2 are the pair that share the most BBAA sites, and P1 and P2 are swapped if necessary so that *D* ≥ 0).

```text
# P1   P2     P3
popA   popB   popC
popA   F1     popC
```

## How the ABBA-BABA test works

### Discordant gene trees and their two causes

When the gene trees of many loci are compared, some disagree with the species tree. Two very different processes produce such discord. In incomplete lineage sorting (ILS), ancestral polymorphism persists through two successive speciation events, so that the lineages of a gene sort into the daughter species in a pattern that differs from the order of speciation. In introgression, alleles move between species through hybridization and backcrossing after the species have diverged. A single discordant gene tree cannot tell the two apart. The ABBA-BABA test can, because the two processes leave different signatures when many sites are counted together.

### Site patterns

Consider three ingroup populations whose relationships are known, ((P1, P2), P3), and an outgroup O that tells us which allele is ancestral (A) and which is derived (B). At a biallelic site where the outgroup carries A, three patterns are informative about the relationships of the ingroups.

<p align="center"><img src="docs/img/abba_baba_schematic.png" alt="BBAA, ABBA and BABA site patterns" width="860"></p>

The BBAA pattern agrees with the species tree and is usually the most common. The two discordant patterns, ABBA (P2 and P3 share the derived allele) and BABA (P1 and P3 share it), are where the test looks. Under incomplete lineage sorting alone, a gene genealogy that groups P2 with P3 is exactly as probable as one that groups P1 with P3, because P1 and P2 are symmetrically related to P3. ABBA and BABA sites should therefore occur at the same frequency, up to sampling noise. Gene flow between P3 and P2 breaks this symmetry by adding genealogies in which P2 and P3 are close relatives, and so it adds ABBA sites but not BABA sites ([Green et al. 2010](https://doi.org/10.1126/science.1188021); [Durand et al. 2011](https://doi.org/10.1093/molbev/msr048)).

### Patterson's D

The test statistic compares the two counts and scales the difference by their sum,

```math
D \;=\; \frac{\sum_{i} \mathrm{ABBA}_i \;-\; \sum_{i} \mathrm{BABA}_i}{\sum_{i} \mathrm{ABBA}_i \;+\; \sum_{i} \mathrm{BABA}_i},
```

so that *D* lies between −1 and 1. A value near 0 is what incomplete lineage sorting alone predicts. A positive value means an excess of ABBA, that is, P2 shares more derived alleles with P3 than P1 does, and a negative value means that P1 is the one sharing the excess. The test was introduced with the analysis of the Neandertal genome ([Green et al. 2010](https://doi.org/10.1126/science.1188021)), its statistical properties were worked out by [Durand et al. (2011)](https://doi.org/10.1093/molbev/msr048), and it is often named after Nick Patterson, who developed the related family of f-statistics ([Reich et al. 2009](https://doi.org/10.1038/nature08365); [Patterson et al. 2012](https://doi.org/10.1534/genetics.112.145037)). [Peter (2016)](https://doi.org/10.1534/genetics.115.183913) gives an accessible account of how *D* relates to these f-statistics.

### Counting with allele frequencies

A population is rarely fixed for one allele, and several individuals usually represent each group. The script therefore follows Dsuite and uses the allele frequency form of the site patterns ([Durand et al. 2011](https://doi.org/10.1093/molbev/msr048); [Malinsky et al. 2021](https://doi.org/10.1111/1755-0998.13265)). Let $`p_{1i}`$, $`p_{2i}`$, $`p_{3i}`$ and $`p_{Oi}`$ be the frequencies of the alternative allele at site *i* in P1, P2, P3 and the outgroup, each computed from the called genotypes of the group's members. The expected contributions of site *i* are

```math
\begin{aligned}
\mathrm{ABBA}_i &= (1-p_{1i})\,p_{2i}\,p_{3i}\,(1-p_{Oi}) \;+\; p_{1i}\,(1-p_{2i})\,(1-p_{3i})\,p_{Oi},\\
\mathrm{BABA}_i &= p_{1i}\,(1-p_{2i})\,p_{3i}\,(1-p_{Oi}) \;+\; (1-p_{1i})\,p_{2i}\,(1-p_{3i})\,p_{Oi},\\
\mathrm{BBAA}_i &= p_{1i}\,p_{2i}\,(1-p_{3i})\,(1-p_{Oi}) \;+\; (1-p_{1i})\,(1-p_{2i})\,p_{3i}\,p_{Oi}.
\end{aligned}
```

The first term of each line is the probability of drawing the pattern when the reference allele is ancestral, and the second term covers the case in which the outgroup carries the alternative allele, so the alternative allele need not be the derived one. With one haploid sample per group the frequencies are 0 or 1 and the formulas reduce to plain counts. A site enters the sums only when every one of the four groups has at least one called genotype, and the number of such sites is reported in the column `sites`.

### What D can and cannot tell you

*D* tests for a departure from the symmetry expected without gene flow. It is not a measure of how much gene flow occurred, because its value also depends on the divergence times and population sizes, which set how many ABBA and BABA sites ILS produces in the first place ([Zheng & Janke 2018](https://doi.org/10.1186/s12859-017-2002-4); [Martin et al. 2015](https://doi.org/10.1093/molbev/msu269)). It does not give the direction of gene flow (from P3 into P2 and from P2 into P3 both produce ABBA), for which five-taxon tests such as D<sub>FOIL</sub> ([Pease & Hahn 2015](https://doi.org/10.1093/sysbio/syv023)) or other approaches reviewed by [Hibbins & Hahn (2022)](https://doi.org/10.1093/genetics/iyab173) are needed. And because it assumes that ABBA and BABA arise at equal rates, it can be misled when substitution rates differ among the lineages, so that homoplasy rather than gene flow produces the asymmetry, a problem that grows with the depth of the divergences tested ([Frankel & Ané 2023](https://doi.org/10.1093/sysbio/syad056); [Koppetsch et al. 2024](https://doi.org/10.1093/sysbio/syae028)).

## The f4-ratio

The f<sub>4</sub>-ratio turns the ABBA excess into an estimate of the proportion of the genome that P2 received from a lineage related to P3, the admixture proportion *f* ([Reich et al. 2009](https://doi.org/10.1038/nature08365); [Patterson et al. 2012](https://doi.org/10.1534/genetics.112.145037)). Writing

```math
S(P_1, P_2; P_3, O) \;=\; \sum_i \left(\mathrm{ABBA}_i - \mathrm{BABA}_i\right),
```

the observed excess is compared with the excess that would be expected if P2 were entirely of P3 origin. That expectation is obtained by splitting the members of P3 at random into two halves, P3a and P3b, and letting P3b stand in for a fully admixed P2,

```math
\hat{f} \;=\; \frac{S(P_1, P_2; P_{3a}, O)}{S(P_1, P_{3b}; P_{3a}, O)}.
```

This is the form used by Dsuite. The split requires at least two individuals in P3, and otherwise the f<sub>4</sub>-ratio is reported as `nan`. Because the split is random, the estimate varies slightly from one split to the next. The option `--f4-reps N` averages *N* random splits and reports their standard deviation in `f4_ratio_sd`, and `--seed` makes the splits reproducible. The f<sub>4</sub>-ratio assumes a single admixture event between lineages that are otherwise correctly placed, and it estimates the contribution of a lineage sister to the sampled P3 rather than of P3 itself, so it is best read as an approximate proportion.

## Standard errors, Z scores and p values

Neighboring SNPs are linked and therefore not independent, which makes the usual binomial standard error of *D* far too small. The script, like Dsuite and ADMIXTOOLS, uses a block jackknife ([Künsch 1989](https://doi.org/10.1214/aos/1176347265); [Busing et al. 1999](https://doi.org/10.1023/A:1008800423698)). The data are divided into *k* blocks (`-k`, 20 by default), *D* is recomputed *k* times leaving out one block at a time, and the spread of these values measures the uncertainty of *D*,

```math
\widehat{\mathrm{SE}}_{J} \;=\; \sqrt{\frac{k-1}{k}\sum_{j=1}^{k}\left(D_{(-j)} - \bar{D}_{(\cdot)}\right)^{2}},
\qquad
Z = \frac{|D|}{\widehat{\mathrm{SE}}},
\qquad
p = \operatorname{erfc}\!\left(\frac{Z}{\sqrt{2}}\right),
```

where $`D_{(-j)}`$ is *D* without block *j* and $`\bar{D}_{(\cdot)}`$ their mean. The p value is two-tailed and rests on the normal approximation of *Z*. A Z score above 3 is the conventional threshold for a significant departure, which corresponds to *p* ≈ 0.0027.

Two choices shape the standard error, and the script makes both explicit.

**How blocks are drawn** (`--block-by`). With `records` (the default), the VCF is divided into *k* stretches with equal numbers of records, which is how Dsuite's `-k` option divides the data. With `sites`, the stretches hold equal numbers of usable sites, those called in all four groups. With `chrom`, every value of the CHROM column is a block of its own. The last option is the natural choice for target capture, RAD ([Eaton & Ree 2013](https://doi.org/10.1093/sysbio/syt032)) or transcriptome data, where each contig or locus is already an independent unit, and for chromosome-level assemblies when there are enough chromosomes. Blocks should always be longer than the distance over which linkage disequilibrium decays, which is why many small blocks of a few SNPs each are not a good idea.

**How the error is estimated** (`--se`). With `jackknife` (the default) the formula above is used. With `chunks`, *D* is computed separately in each block and the standard error is the standard deviation of these block values divided by $`\sqrt{k}`$. The second form reproduces the standard error that Dsuite `DtriosCombine` reports when a data set is analyzed in chunks and the results are combined, and it is provided so that analyses run in that way can be matched.

Different block layouts and estimators give somewhat different standard errors, and therefore different Z scores, for exactly the same *D*. In the test data the standard error of the first trio is 0.041 with the default, 0.037 with `--se chunks` and 0.043 with `--block-by chrom`. Such differences are expected, and a conclusion should not hinge on them. Report which option you used; the script writes the settings into the first line of every output table.

When many trios are tested, some will reach *p* < 0.05 by chance alone. The option `--adjust` adds a column `p_adj` corrected for the number of trios, by the Bonferroni method, by the sequential method of Holm (1979), or by the false discovery rate of [Benjamini & Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x). Very small p values that fall below the smallest number a computer can represent (about 10<sup>−308</sup>) are printed as `0`, whereas Dsuite bounds its p values at 2.3 × 10<sup>−16</sup>.

## The hybrid index and the triangle plot

### From morphological scores to genomic markers

The hybrid index is older than DNA sequencing. Edgar Anderson, studying American spiderworts (*Tradescantia*), scored plants for a series of morphological characters in which two species differed, giving each character the lowest score for the state of one species and the highest for the state of the other, and summed the scores into a single index that placed each plant on a scale between the two parents ([Anderson 1936](https://doi.org/10.2307/2394165)). The same work led him to recognize that hybrids backcrossing into one parent can carry its genes across the species boundary, the process he and Hubricht named introgressive hybridization ([Anderson & Hubricht 1938](https://doi.org/10.1002/j.1537-2197.1938.tb09237.x); [Anderson 1949](https://doi.org/10.5962/bhl.title.4553)). Molecular markers later replaced morphology ([Barton & Hewitt 1985](https://doi.org/10.1146/annurev.es.16.110185.000553); [Buerkle 2005](https://doi.org/10.1111/j.1471-8286.2005.01011.x); [Gompert & Buerkle 2010](https://doi.org/10.1111/j.1755-0998.2009.02733.x)), but the logic is unchanged. One scores an individual at characters that distinguish the parents and asks what share of its scores comes from each.

An index on its own cannot distinguish an F1 hybrid from an advanced-generation hybrid swarm, since both sit halfway between the parents. [Fitzpatrick (2012)](https://doi.org/10.1186/1471-2148-12-131) showed that adding a second quantity, the interspecific heterozygosity, separates the early-generation classes, and the plot of one against the other has become known as the triangle plot ([Wiens et al. 2025](https://doi.org/10.1038/s41437-025-00760-2)).

### Ancestry-informative markers

The calculation uses ancestry-informative markers (AIMs), sites at which the two parental groups differ sharply. By default the script takes only fixed differences, sites at which every called member of parent 1 carries one allele and every called member of parent 2 the other (`--min-diff 1`). A lower threshold, such as `--min-diff 0.9`, admits nearly fixed sites as well, at which the allele frequencies of the parents differ by at least 0.9, which adds markers when the parental samples are large but also adds noise. A site is used only if at least `--min-called1` members of parent 1 and `--min-called2` members of parent 2 are genotyped there (2 and 4 by default, the values used in the original study, where the second parent was the better sampled). With small parental samples, many sites look fixed only by chance, so it pays to set these thresholds as high as your sampling allows.

The samples you want to classify must not be members of either parental group. If they were, they would help define the markers and their scores would be biased towards the parent they were assigned to.

### The two quantities

At each AIM *l*, the allele that is more common in parent 2 is the parent 2 allele. For sample *s* with alternative allele frequency $`x_{sl}`$ (0, ½ or 1 in a diploid), let $`d_{sl}`$ be the dose of the parent 2 allele, equal to $`x_{sl}`$ when the parent 2 allele is the alternative one and to $`1-x_{sl}`$ otherwise. Over the $`L_s`$ markers at which the sample is genotyped,

```math
h_s \;=\; \frac{1}{L_s}\sum_{l=1}^{L_s} d_{sl}
\qquad\text{and}\qquad
H_s \;=\; \frac{1}{L_s}\sum_{l=1}^{L_s} \mathbf{1}\!\left[\,0 < x_{sl} < 1\,\right].
```

The **hybrid index** *h* is the proportion of the sample's alleles at the markers that come from parent 2. It is 0 for a pure parent 1 individual and 1 for a pure parent 2 individual, and it estimates the share of the genome inherited from each parent. The **interspecific heterozygosity** *H* is the share of markers at which the sample carries one allele from each parent. It reflects how recently the two parental genomes came together, because every generation of recombination and segregation after the F1 converts heterozygous markers into homozygous ones.

### Reading the triangle

A marker can be heterozygous only if the individual carries at least one allele of each parent, so *H* can never exceed 2*h* or 2(1 − *h*). All possible individuals therefore lie inside a triangle with corners at the two parents and at the F1, and the early-generation classes have fixed expected positions ([Fitzpatrick 2012](https://doi.org/10.1186/1471-2148-12-131)).

| Class | Hybrid index *h* | Interspecific heterozygosity *H* | Where it sits |
|---|---|---|---|
| Parent 1 | 0 | 0 | bottom left corner |
| Parent 2 | 1 | 0 | bottom right corner |
| F1 | 0.5 | 1 | apex |
| F2 | 0.5 | 0.5 | center |
| First backcross to parent 1 | 0.25 | 0.5 | middle of the left edge |
| First backcross to parent 2 | 0.75 | 0.5 | middle of the right edge |
| Later generations and hybrid swarms | variable | below 0.5, falling each generation | interior, sinking towards the base |

These values are expectations. Individuals scatter around them because recombination is a random process and the markers are linked, and the scatter is wider when there are few chromosomes or few markers. A sample far below the apex but at *h* ≈ 0.5 with very low heterozygosity is not a hybrid of the two parents at all but most often a third lineage equally distant from both, a point illustrated by population popD in the [tutorial](#tutorial-on-simulated-data-with-a-known-history).

The triangle plot complements the D statistic. *D* asks whether two lineages have shared genes at some time in their history and is sensitive to old, diluted introgression. The triangle asks whether one individual is a recent hybrid and of which generation. An individual can show a strong *D* and an F1-like triangle position (a recent hybrid), a strong *D* and a parental position (old introgression whose segments are no longer heterozygous), or neither.

## Tutorial on simulated data with a known history

### The simulated data

The folder `test_data` holds a data set simulated with msprime ([Baumdicker et al. 2022](https://doi.org/10.1093/genetics/iyab229)) by the script `test_data/simulate_test_data.py`, so that the right answers are known in advance. Five populations, each with an effective size of 10,000, are related by the tree (((popA, popB), popC), popD) with an Outgroup. Two thousand generations ago, 15% of the gene pool of popB was replaced by genomes from popC, so the true admixture proportion is *f* = 0.15. Twenty contigs of 500 kb were simulated, which yielded 76,429 SNPs. Eight hybrids between popA and popC were then assembled from the genomes of additional individuals of these two populations, two of each class (F1, F2, BC1_A backcrossed to popA, and BC1_C backcrossed to popC). The file `sets.txt` places every class in its own group, and `sets_species.txt` leaves the hybrids out (`xxx`) for an analysis of the species alone.

### Step 1. Testing for introgression

```bash
python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets.txt \
    -t test_data/trios.txt --f4-reps 20 -o D.tsv -p D.png --annotate-f4
```

<p align="center"><img src="docs/img/screenshot_dtrios.png" alt="Running dtrios on the test data" width="800"></p>

The first trio asks whether popB shares more derived alleles with popC than its sister popA does. It does, clearly (*D* = 0.381, Z = 9.4, *p* ≈ 6 × 10<sup>−21</sup>), and the f<sub>4</sub>-ratio of 0.142 ± 0.002 over 20 random splits recovers the simulated admixture proportion of 0.15 closely. The second trio is a control, in which popD replaces popC as P3. No gene flow involved popD, and *D* = 0.032 (Z = 0.77, *p* = 0.44) is indistinguishable from zero, as it should be. The remaining trios test the hybrids one class at a time as P2. All three show a strong excess of derived alleles shared with popC, and their f<sub>4</sub>-ratios of 0.49 for the F1, 0.53 for the F2 and 0.20 for the first backcross to popA are close to the expected proportions of popC ancestry of 0.5, 0.5 and 0.25. The p values of the F1 and F2 trios are printed as 0 because they are smaller than 10<sup>−308</sup>.

<p align="center"><img src="docs/img/example_dstats.png" alt="Forest plot of D" width="720"></p>

The forest plot shows each trio with its 95% confidence interval (*D* ± 1.96 SE). Significant trios are drawn in orange and the others in grey, and a trio whose interval does not cross the dashed line at zero is significant at the 5% level.

### Step 2. Classifying the hybrids

```bash
python abba_baba.py hybrid-index -i test_data/simulated.vcf.gz -s test_data/sets.txt \
    -1 popA -2 popC -o hybrid_index.tsv -p triangle.png --sites-out aims.tsv
```

<p align="center"><img src="docs/img/screenshot_hybrid_index.png" alt="Running hybrid-index on the test data" width="760"></p>

The two parental groups differ at 2,139 fixed differences. The parental samples score exactly 0 and 1, as they must, since they defined the markers. The two F1 hybrids sit at the apex (*h* ≈ 0.50, *H* ≈ 0.97), the F2 hybrids in the center (*h* ≈ 0.50, *H* ≈ 0.53 and 0.56), and the backcrosses on the two edges of the triangle, those to popA near *h* = 0.2 and those to popC near *h* = 0.75, with 38 to 52% of their markers heterozygous against an expectation of 50%. The spread around the expected positions is wide here because the simulation has only 20 contigs, each with a single crossover.

<p align="center"><img src="docs/img/example_triangle.png" alt="Triangle plot" width="560"></p>

Two groups that are not hybrids between popA and popC are instructive. The six popD individuals fall at *h* ≈ 0.51 with almost no heterozygosity. They are an independent lineage that is equally distant from both parents, so they carry the popA allele at some markers and the popC allele at others, almost always in homozygous form. Without the heterozygosity axis they would be indistinguishable from F1 hybrids. The popB individuals lie inside the triangle at *h* ≈ 0.27 and *H* ≈ 0.27. Part of this reflects their genuine popC ancestry from the old admixture pulse, and part reflects that popB, though close to popA, is not popA and so does not share all of its fixed alleles. The hybrid index measures ancestry relative to the two parental samples, and it should be read as ancestry only for individuals that could plausibly descend from those two parents.

## Command reference

Every command prints its full list of options with `-h`. Options shared by several commands are listed once.

### Input and output (dtrios, hybrid-index)

| Option | Default | Meaning |
|---|---|---|
| `-i`, `--input VCF` | required | VCF of SNPs, plain or gzipped |
| `-s`, `--sets FILE` | required | sample and group, in two columns |
| `-o`, `--output FILE` | standard output | tab-separated results |
| `-p`, `--plot FILE` | none | also draw the figure; the format follows the extension (`.png`, `.pdf`, `.svg`, `.tiff`, `.jpg`) |
| `--ignore-group NAME` | `xxx` | samples in this group are left out |
| `-q`, `--quiet` | off | no progress messages |

The positional form of version 1.0, `abba_baba.py dtrios VCF SETS`, is still accepted.

### dtrios

| Option | Default | Meaning |
|---|---|---|
| `-t`, `--trios FILE` | all trios | file with one trio per line, `P1 P2 P3` |
| `--trio P1 P2 P3` | | a single trio; may be repeated, and may be combined with `-t` |
| `--outgroup NAME` | `Outgroup` | name of the outgroup in the sets file |
| `-k`, `--blocks N` | 20 | number of blocks for the standard error (ignored with `--block-by chrom`) |
| `--block-by` | `records` | blocks of equal numbers of VCF records (`records`), of usable sites (`sites`), or one per CHROM (`chrom`) |
| `--se` | `jackknife` | delete-one block jackknife (`jackknife`), or the standard deviation of per-block *D* over $`\sqrt{k}`$ (`chunks`) |
| `--adjust` | `none` | p value correction for the number of trios: `bonferroni`, `holm` or `fdr` |
| `--f4-reps N` | 1 | random splits of P3 averaged for the f<sub>4</sub>-ratio |
| `--seed N` | 1 | random seed for the splits |
| `--min-informative N` | 50 | warn when a trio rests on fewer than *N* ABBA plus BABA sites |

### hybrid-index

| Option | Default | Meaning |
|---|---|---|
| `-1`, `--parent1 GROUP` | required | parental group scored 0 |
| `-2`, `--parent2 GROUP` | required | parental group scored 1 |
| `--min-called1 N` | 2 | genotyped members of parent 1 needed at a marker |
| `--min-called2 N` | 4 | genotyped members of parent 2 needed at a marker |
| `--min-diff X` | 1.0 | allele frequency difference between the parents for a marker; 1 means fixed differences only |
| `--groups LIST` | all | comma-separated groups to report |
| `--exclude LIST` | `Outgroup` | comma-separated groups not to report |
| `--sites-out FILE` | none | write the markers with their positions and parental allele frequencies |

### plot-dstats and plot-triangle

These commands redraw a figure from a table written earlier, so the appearance of a figure can be refined without recomputing the statistics.

```bash
python abba_baba.py plot-dstats   -i D.tsv            -o D.pdf        [style options]
python abba_baba.py plot-triangle -i hybrid_index.tsv -o triangle.pdf [style options]
```

`plot-triangle` reads the names of the parental groups from the first line of the table and accepts `-1` and `-2` to override them.

## Output files

### dtrios table

The first line, starting with `#`, records the version and the settings of the run. The columns follow.

| Column | Meaning |
|---|---|
| `P1`, `P2`, `P3` | the trio |
| `D` | Patterson's *D*; positive values mean P2 and P3 share an excess of derived alleles |
| `SE` | standard error of *D* from the blocks |
| `Z` | \|*D*\| / SE |
| `p` | two-tailed p value |
| `p_adj` | corrected p value, present only with `--adjust` |
| `f4_ratio` | estimated admixture proportion, mean over `--f4-reps` splits |
| `f4_ratio_sd` | standard deviation of the f<sub>4</sub>-ratio over the splits (`nan` with one split) |
| `BBAA`, `ABBA`, `BABA` | summed site pattern counts; ABBA plus BABA is the number of informative sites behind *D* |
| `sites` | sites called in all four groups |

### hybrid-index table

| Column | Meaning |
|---|---|
| `sample`, `group` | the sample and its group |
| `aims_called` | markers at which this sample is genotyped |
| `hybrid_index` | proportion of parent 2 alleles, *h* |
| `interspecific_heterozygosity` | proportion of markers that are heterozygous, *H* |

The optional `--sites-out` table lists each marker's `CHROM`, `POS`, the alternative allele frequency in each parent and whether the parent 2 allele is `REF` or `ALT`. It is useful for checking where the markers lie in the genome or for genotyping them in further samples.

## Customizing the figures

All plotting options work with `dtrios -p`, `hybrid-index -p`, `plot-dstats` and `plot-triangle`.

| Option | Default | Meaning |
|---|---|---|
| `--title TEXT` | none | figure title |
| `--font NAME` | DejaVu Sans | font family, such as `Arial`, `Helvetica` or `"Times New Roman"`, if installed |
| `--font-size PT` | 10 | base font size; labels and annotations are scaled from it |
| `--width IN`, `--height IN` | automatic | figure size in inches (a typical journal column is 3.3 to 3.5 inches wide, a full page 6.7 to 7.2) |
| `--dpi N` | 300 | resolution of raster formats; vector formats (`.pdf`, `.svg`) are resolution-independent and keep text editable |
| `--marker-size PT` | 7 | size of the points |
| `--labels FILE` | none | two tab-separated columns, a group or sample name and the label to print; text between asterisks is set in italics |
| `--style NAME` | none | any matplotlib style sheet, such as `ggplot` or `seaborn-v0_8-whitegrid` |
| `--no-grid` | off | hide grid lines |
| `--legend-loc LOC` | `best` | legend position, such as `"upper left"` |
| `--color-sig`, `--color-ns` | orange, grey | colors of significant and non-significant trios (forest plot) |
| `--alpha A` | 0.05 | significance level used for the colors (uses `p_adj` when present) |
| `--sort` | `input` | order of trios in the forest plot, as given, by `D` or by `Z` |
| `--annotate-f4` | off | print the f<sub>4</sub>-ratio beside each trio |
| `--palette NAME` | `okabe-ito` | group colors in the triangle plot; `okabe-ito` is safe for color-blind readers, `c64` matches the logo, `grey` suits print, and any matplotlib colormap name (`viridis`, `tab10`) also works |
| `--colors LIST` | none | colors in group order (`"#0072B2,#D55E00"`) or for named groups (`popA=#0072B2,F1=red`) |
| `--annotate` | `none` | label points in the triangle plot: `none`, `tested` (samples outside the two parental groups) or `all` |
| `--no-classes` | off | hide the expected positions of the hybrid classes |

A labels file that prints species names in italics might look like this.

```text
popA	*Solanum commersonii*
popB	*S. malmeanum*
popC	*S. chacoense* (south)
F1	F1 hybrid
```

For example, a figure for a two-column journal page in Arial, sorted by *D*, as an editable PDF.

```bash
python abba_baba.py plot-dstats -i D.tsv -o Fig_D.pdf --labels labels.txt \
    --font Arial --font-size 8 --width 3.4 --sort D --color-sig "#0072B2"
```

## How abba_baba.py differs from Dsuite and other tools

[Dsuite](https://github.com/millanek/Dsuite) ([Malinsky et al. 2021](https://doi.org/10.1111/1755-0998.13265)) is the standard program for D statistics from VCF files, and abba_baba.py follows it closely by design. Both use the same allele frequency estimators, the same SETS format and the same random split of P3 for the f<sub>4</sub>-ratio, and on the same input their *D* values and ABBA, BABA and BBAA counts agree to six decimal places. The two programs differ in purpose and in four details.

The first difference is scale and scope. Dsuite is written in C++, reads very large VCFs quickly and offers much more, including the f-branch statistic that maps excess allele sharing onto the branches of a tree ([Malinsky et al. 2018](https://doi.org/10.1038/s41559-018-0717-x)), sliding-window statistics for locating introgressed regions ([Martin et al. 2015](https://doi.org/10.1093/molbev/msu269)) and analyses of quartets. abba_baba.py reads the VCF in pure Python and is suited to data sets of up to a few million genotypes, such as target capture, RAD, transcriptome or genome skimming data. For whole-genome resequencing of many samples, Dsuite is the better tool. The second difference is the standard error, which is where the two programs most often disagree in practice. Dsuite divides the data into blocks of equal numbers of variants. abba_baba.py does the same by default but also offers blocks of usable sites and blocks defined by contigs or chromosomes, and it reproduces with `--se chunks` the different estimator of `DtriosCombine`, so that the Z scores of the two programs can be compared directly when needed. The third difference lies in the p values, which Dsuite bounds at 2.3 × 10<sup>−16</sup> and abba_baba.py reports down to about 10<sup>−308</sup>, and in the option to correct them for the number of trios. The fourth is the hybrid index, interspecific heterozygosity and triangle plot, which Dsuite does not compute, together with finished figures for both analyses.

Other tools address neighboring questions. ADMIXTOOLS ([Patterson et al. 2012](https://doi.org/10.1534/genetics.112.145037)) computes *D* and f-statistics from EIGENSTRAT files with a weighted block jackknife and is the reference implementation in human population genetics. ANGSD ([Korneliussen et al. 2014](https://doi.org/10.1186/s12859-014-0356-4)) computes *D* from genotype likelihoods, which suits low-coverage data where genotypes cannot be called reliably ([Soraggi et al. 2018](https://doi.org/10.1534/g3.117.300192)). HyDe ([Blischak et al. 2018](https://doi.org/10.1093/sysbio/syy023)) uses phylogenetic invariants to test hybrid speciation and estimate the parental contributions, and D<sub>FOIL</sub> ([Pease & Hahn 2015](https://doi.org/10.1093/sysbio/syv023)) infers the direction of gene flow among five taxa. For hybrid classification, NewHybrids ([Anderson & Thompson 2002](https://doi.org/10.1093/genetics/160.3.1217)) assigns individuals to genotype classes with posterior probabilities, introgress ([Gompert & Buerkle 2010](https://doi.org/10.1111/j.1755-0998.2009.02733.x)) estimates hybrid indices by maximum likelihood and fits genomic clines, and triangulaR ([Wiens et al. 2025](https://doi.org/10.1038/s41437-025-00760-2)) builds triangle plots in R. abba_baba.py brings a D test and a triangle plot together in one place, from the same files, for the common case in which one wants to know both whether two lineages have exchanged genes and whether particular samples are recent hybrids.

## Good practice and common pitfalls

**Choose the trio from the tree.** P1 and P2 must be sister groups, and P3 and the outgroup must lie outside them, in a tree inferred independently, preferably from nuclear data. If P1 and P2 are not sisters, *D* reflects their topology rather than gene flow. Groups that are polyphyletic in the tree should be split before testing.

**Choose the outgroup with care.** The outgroup polarizes every site, so it must be outside the ingroup, close enough to align well and as free as possible of gene flow with the ingroup. A polyploid outgroup is acceptable, since genotypes of any ploidy are read as allele frequencies, but a strongly divergent one inflates homoplasy.

**Count your informative sites.** The precision of *D* rests on ABBA plus BABA, not on the number of SNPs in the VCF. A trio with a few dozen informative sites can show a large *D* that is not significant, and an absence of significance in such a trio is not evidence of an absence of gene flow. The script warns when ABBA plus BABA falls below `--min-informative`.

**Make blocks larger than linkage.** Use at least 20 blocks, each long enough to contain many independent genealogies. With target capture data, `--block-by chrom` treats each locus as a block.

**Correct for multiple testing.** When many trios are tested, report `--adjust holm` or `--adjust fdr` values alongside the raw p values.

**Interpret D as evidence, not as a quantity.** A significant *D* shows that gene flow is the most likely explanation of an asymmetry, given the assumptions. It does not show how much gene flow occurred (use the f<sub>4</sub>-ratio for that), when it occurred or in which direction, and with deep divergences, rate variation among lineages can create a false signal ([Frankel & Ané 2023](https://doi.org/10.1093/sysbio/syad056); [Koppetsch et al. 2024](https://doi.org/10.1093/sysbio/syae028)).

**Check odd samples before interpreting them.** Reference bias, contamination and file errors all leave signatures in a VCF. A sample that is homozygous for the reference allele at nearly every site, or that has no missing genotypes when all others do, points to a mapping or file problem rather than to biology. A sample that is heterozygous at most markers but with strongly unequal read counts for the two alleles points to a mixture of two DNA samples, whereas a true F1 hybrid shows balanced allele ratios near 0.5. Such checks take minutes and can save a paper.

**Sample the parents well.** The hybrid index is only as good as its markers. Small parental samples make many shared polymorphisms look like fixed differences, which pulls non-hybrid individuals towards the middle of the triangle. Increase `--min-called1` and `--min-called2` as far as sampling allows, and keep the individuals to be tested out of the parental groups.

## Testing and reproducing the figures

The test suite checks the site pattern formulas, the p value corrections, the reading of genotypes of different ploidy, the recovery of the simulated admixture proportion, the positions of the simulated hybrid classes and the command line.

```bash
python -m pip install pytest
python -m pytest -q
```

The figures of this manual are rebuilt from the test data by `python docs/make_figures.py`, the logo by `python docs/make_logo.py`, and the test data themselves by `python test_data/simulate_test_data.py` (which needs `pip install msprime`).

## How to cite

If you use abba_baba.py in published work, please cite the script and the papers on which its methods rest.

> Poczai, P. (2026). abba_baba.py: ABBA-BABA tests and hybrid index from VCF files, version 1.1.0. University of Helsinki. https://github.com/Pangolin69/abba_baba

A BibTeX entry and the machine-readable `CITATION.cff` are included in the repository, and GitHub shows a "Cite this repository" button once the file is in place. Depending on which parts of the script you use, the following works should also be cited. For the ABBA-BABA test and its allele frequency form, [Green et al. (2010)](https://doi.org/10.1126/science.1188021) and [Durand et al. (2011)](https://doi.org/10.1093/molbev/msr048). For the f<sub>4</sub>-ratio, [Reich et al. (2009)](https://doi.org/10.1038/nature08365) and [Patterson et al. (2012)](https://doi.org/10.1534/genetics.112.145037). For the estimators and the conventions that the script reproduces, [Malinsky et al. (2021)](https://doi.org/10.1111/1755-0998.13265). For the block jackknife, [Künsch (1989)](https://doi.org/10.1214/aos/1176347265). For the hybrid index and interspecific heterozygosity, [Fitzpatrick (2012)](https://doi.org/10.1186/1471-2148-12-131), and for p value corrections, Holm (1979) or [Benjamini & Hochberg (1995)](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x). A Methods sentence might read as follows.

> Introgression was tested with Patterson's D (Green et al. 2010; Durand et al. 2011) and the admixture proportion estimated with the f<sub>4</sub>-ratio (Patterson et al. 2012) in abba_baba.py v1.1.0 (Poczai 2026), which implements the allele frequency estimators of Dsuite Dtrios (Malinsky et al. 2021), with standard errors from a delete-one block jackknife over 20 blocks (Künsch 1989). Hybrid classes were assessed from the hybrid index and interspecific heterozygosity at fixed differences between the parental species (Fitzpatrick 2012).

```bibtex
@software{poczai_abba_baba_2026,
  author  = {Poczai, Peter},
  title   = {abba_baba.py: ABBA-BABA tests and hybrid index from VCF files},
  version = {1.1.0},
  year    = {2026},
  publisher = {University of Helsinki},
  url     = {https://github.com/Pangolin69/abba_baba}
}
```

## License, contact and acknowledgments

abba_baba.py is released under the MIT License (see `LICENSE`). Questions, bug reports and suggestions are welcome as GitHub issues.

Peter Poczai, Museomics Research Group, Finnish Museum of Natural History (LUOMUS), University of Helsinki, Finland. ORCID [0009-0008-1228-4668](https://orcid.org/0009-0008-1228-4668).

The statistics follow the definitions of Dsuite by Milan Malinsky, Michael Matschiner and Hannes Svardal, whose clear documentation made the comparison possible. The color-blind safe default palette is that of Masataka Okabe and Kei Ito.

## References

Anderson, E. (1936). Hybridization in American Tradescantias. *Annals of the Missouri Botanical Garden*, 23, 511–525. https://doi.org/10.2307/2394165

Anderson, E. (1949). *Introgressive hybridization*. New York, John Wiley & Sons. https://doi.org/10.5962/bhl.title.4553

Anderson, E., & Hubricht, L. (1938). Hybridization in *Tradescantia*. III. The evidence for introgressive hybridization. *American Journal of Botany*, 25, 396–402. https://doi.org/10.1002/j.1537-2197.1938.tb09237.x

Anderson, E. C., & Thompson, E. A. (2002). A model-based method for identifying species hybrids using multilocus genetic data. *Genetics*, 160, 1217–1229. https://doi.org/10.1093/genetics/160.3.1217

Barton, N. H., & Hewitt, G. M. (1985). Analysis of hybrid zones. *Annual Review of Ecology and Systematics*, 16, 113–148. https://doi.org/10.1146/annurev.es.16.110185.000553

Baumdicker, F., Bisschop, G., Goldstein, D., et al. (2022). Efficient ancestry and mutation simulation with msprime 1.0. *Genetics*, 220, iyab229. https://doi.org/10.1093/genetics/iyab229

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society, Series B*, 57, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

Blischak, P. D., Chifman, J., Wolfe, A. D., & Kubatko, L. S. (2018). HyDe: a Python package for genome-scale hybridization detection. *Systematic Biology*, 67, 821–829. https://doi.org/10.1093/sysbio/syy023

Buerkle, C. A. (2005). Maximum-likelihood estimation of a hybrid index based on molecular markers. *Molecular Ecology Notes*, 5, 684–687. https://doi.org/10.1111/j.1471-8286.2005.01011.x

Busing, F. M. T. A., Meijer, E., & van der Leeden, R. (1999). Delete-m jackknife for unequal m. *Statistics and Computing*, 9, 3–8. https://doi.org/10.1023/A:1008800423698

Durand, E. Y., Patterson, N., Reich, D., & Slatkin, M. (2011). Testing for ancient admixture between closely related populations. *Molecular Biology and Evolution*, 28, 2239–2252. https://doi.org/10.1093/molbev/msr048

Eaton, D. A. R., & Ree, R. H. (2013). Inferring phylogeny and introgression using RADseq data: an example from flowering plants (*Pedicularis*: Orobanchaceae). *Systematic Biology*, 62, 689–706. https://doi.org/10.1093/sysbio/syt032

Fitzpatrick, B. M. (2012). Estimating ancestry and heterozygosity of hybrids using molecular markers. *BMC Evolutionary Biology*, 12, 131. https://doi.org/10.1186/1471-2148-12-131

Frankel, L. E., & Ané, C. (2023). Summary tests of introgression are highly sensitive to rate variation across lineages. *Systematic Biology*, 72, 1357–1369. https://doi.org/10.1093/sysbio/syad056

Gompert, Z., & Buerkle, C. A. (2010). introgress: a software package for mapping components of isolation in hybrids. *Molecular Ecology Resources*, 10, 378–384. https://doi.org/10.1111/j.1755-0998.2009.02733.x

Green, R. E., Krause, J., Briggs, A. W., et al. (2010). A draft sequence of the Neandertal genome. *Science*, 328, 710–722. https://doi.org/10.1126/science.1188021

Harris, C. R., Millman, K. J., van der Walt, S. J., et al. (2020). Array programming with NumPy. *Nature*, 585, 357–362. https://doi.org/10.1038/s41586-020-2649-2

Hibbins, M. S., & Hahn, M. W. (2022). Phylogenomic approaches to detecting and characterizing introgression. *Genetics*, 220, iyab173. https://doi.org/10.1093/genetics/iyab173

Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6, 65–70.

Hunter, J. D. (2007). Matplotlib: a 2D graphics environment. *Computing in Science & Engineering*, 9, 90–95. https://doi.org/10.1109/MCSE.2007.55

Koppetsch, T., Malinsky, M., & Matschiner, M. (2024). Towards reliable detection of introgression in the presence of among-species rate variation. *Systematic Biology*, 73, 769–788. https://doi.org/10.1093/sysbio/syae028

Korneliussen, T. S., Albrechtsen, A., & Nielsen, R. (2014). ANGSD: analysis of next generation sequencing data. *BMC Bioinformatics*, 15, 356. https://doi.org/10.1186/s12859-014-0356-4

Künsch, H. R. (1989). The jackknife and the bootstrap for general stationary observations. *The Annals of Statistics*, 17, 1217–1241. https://doi.org/10.1214/aos/1176347265

Malinsky, M., Matschiner, M., & Svardal, H. (2021). Dsuite: fast D-statistics and related admixture evidence from VCF files. *Molecular Ecology Resources*, 21, 584–595. https://doi.org/10.1111/1755-0998.13265

Malinsky, M., Svardal, H., Tyers, A. M., et al. (2018). Whole-genome sequences of Malawi cichlids reveal multiple radiations interconnected by gene flow. *Nature Ecology & Evolution*, 2, 1940–1955. https://doi.org/10.1038/s41559-018-0717-x

Martin, S. H., Davey, J. W., & Jiggins, C. D. (2015). Evaluating the use of ABBA-BABA statistics to locate introgressed loci. *Molecular Biology and Evolution*, 32, 244–257. https://doi.org/10.1093/molbev/msu269

Patterson, N., Moorjani, P., Luo, Y., et al. (2012). Ancient admixture in human history. *Genetics*, 192, 1065–1093. https://doi.org/10.1534/genetics.112.145037

Pease, J. B., & Hahn, M. W. (2015). Detection and polarization of introgression in a five-taxon phylogeny. *Systematic Biology*, 64, 651–662. https://doi.org/10.1093/sysbio/syv023

Peter, B. M. (2016). Admixture, population structure, and F-statistics. *Genetics*, 202, 1485–1501. https://doi.org/10.1534/genetics.115.183913

Reich, D., Thangaraj, K., Patterson, N., Price, A. L., & Singh, L. (2009). Reconstructing Indian population history. *Nature*, 461, 489–494. https://doi.org/10.1038/nature08365

Soraggi, S., Wiuf, C., & Albrechtsen, A. (2018). Powerful inference with the D-statistic on low-coverage whole-genome data. *G3: Genes, Genomes, Genetics*, 8, 551–566. https://doi.org/10.1534/g3.117.300192

Wiens, B. J., DeCicco, L. H., & Colella, J. P. (2025). triangulaR: an R package for identifying AIMs and building triangle plots using SNP data from hybrid zones. *Heredity*, 134, 251–262. https://doi.org/10.1038/s41437-025-00760-2

Zheng, Y., & Janke, A. (2018). Gene flow analysis method, the D-statistic, is robust in a wide parameter space. *BMC Bioinformatics*, 19, 10. https://doi.org/10.1186/s12859-017-2002-4
