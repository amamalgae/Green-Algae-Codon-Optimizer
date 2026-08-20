#!/usr/bin/env bash
# Rebuilds the bundled host models from their sources, with the provenance strings the
# committed models carry. Run from the repository root.
#
# The inputs are not in the repository (too large, and redistributable only under their own
# terms). Download them first, from NCBI BioProject PRJNA1195245:
#   haplotype 1 (A haplotype, the reference model): chromosomes CM116589-CM116600
#   haplotype 2 (independent validation):           chromosomes CM116577-CM116588
# For each, fetch both the GenBank annotation and the matching chromosome FASTA. The
# GenBank records are CON division and carry no sequence, which is why the FASTA is needed.
#
#   usage: scripts/build-models.sh <h1-fasta-dir> <h1-genbank-dir> [<h2-fasta-dir> <h2-genbank-dir>]

set -euo pipefail

H1_FASTA=${1:?path to the haplotype 1 FASTA directory}
H1_GB=${2:?path to the haplotype 1 GenBank directory}

node cli/algae-splice.ts build-model \
  --genome "$H1_FASTA" --annotation "$H1_GB" --id apro-utex250a \
  --source "NCBI GenBank CM116589-CM116600 (Auxenochlorella protothecoides x A. symbiontica UTEX 250-A, haplotype 1 / A haplotype), BioProject PRJNA1195245" \
  --note "Primary reference model. Annotation from the CON-division GenBank records; sequence from the matching chromosome FASTA." \
  --out models/apro-utex250a.json --report models/apro-utex250a.report.json

if [ $# -ge 4 ]; then
  node cli/algae-splice.ts build-model \
    --genome "$3" --annotation "$4" --id apro-utex250a-h2 \
    --source "NCBI GenBank CM116577-CM116588 (Auxenochlorella protothecoides x A. symbiontica UTEX 250-A, haplotype 2), BioProject PRJNA1195245" \
    --note "Annotation from the CON-division GenBank records; sequence from the matching chromosome FASTA." \
    --out models/apro-utex250a-h2.json --report models/apro-utex250a-h2.report.json
fi

echo
echo "Rebuilt. The two haplotypes are annotated independently, so their models should agree:"
echo "per-position base probabilities within ~0.002 and thresholds within 0.001 (docs/data-requirements.md section 8)."
