#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")/../.." && pwd)
output=${1:-"$root/results/preview/literature"}
mkdir -p "$output"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# NCBI BLAST+ 2.17.0+ was used for the frozen result.
makeblastdb -in "$root/results/literature/source_data/reviewed_HPPK.fasta" \
  -dbtype prot -parse_seqids -out "$work/hppk_reviewed_db"
psiblast -query "$root/data/raw/HPPK.fasta" -db "$work/hppk_reviewed_db" \
  -num_iterations 3 -evalue 0.001 -inclusion_ethresh 0.001 \
  -outfmt '7 qseqid sseqid pident length qstart qend sstart send evalue bitscore qcovs stitle' \
  -out "$output/psiblast_hits.tsv" -out_ascii_pssm "$output/psiblast_pssm.txt"
