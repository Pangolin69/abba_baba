#!/usr/bin/env bash
# Runs both analyses on the bundled test data and writes the results to example_results/.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p example_results

python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets.txt -t test_data/trios.txt \
    --f4-reps 20 -o example_results/D.tsv -p example_results/D.png --annotate-f4

python abba_baba.py dtrios -i test_data/simulated.vcf.gz -s test_data/sets_species.txt \
    --adjust holm -o example_results/D_all_trios.tsv

python abba_baba.py hybrid-index -i test_data/simulated.vcf.gz -s test_data/sets.txt -1 popA -2 popC \
    -o example_results/hybrid_index.tsv -p example_results/triangle.png --sites-out example_results/aims.tsv
