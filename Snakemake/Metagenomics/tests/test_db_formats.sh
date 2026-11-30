#!/usr/bin/env bash
# Runs the taxonomy step with every supported reference-database format on the smoke-test ASVs and checks
# that each one calls Bacillus, Escherichia and Lactobacillus.
#
# Prerequisites (from the project root):
#   pixi run smoke                                # produces results/05_asv/
#   pixi run smoke-dbs                            # mock databases in all formats
#   pixi run -e kraken build-mock-kraken-db       # tiny Kraken2 database
#   pixi run test-db-formats
set -uo pipefail
cd "$(dirname "$0")/.."
BASE="reads_dir=tests/mock/reads sample_sheet=tests/mock/samples.csv min_sample_depth=100 min_cluster_size=3 group_column=group"
DB=tests/mock/dbs
fail=0

check() {
  pixi run --frozen python -c "
import pandas as pd, sys
t = pd.read_csv('results/06_taxonomy/asv_taxonomy.tsv', sep='\t')
got = sorted(t['Genus'])
want = ['Bacillus', 'Escherichia', 'Lactobacillus']
sys.exit(0 if got == want and (t['Species'] != 'Unclassified').all() else 1)"
}

run() {
  local label="$1"; shift
  rm -rf results/06_taxonomy logs/taxonomy
  if pixi run run results/06_taxonomy/asv_taxonomy.tsv --config $BASE "$@" > /tmp/dbtest.log 2>&1 && check; then
    echo "PASS  $label"
  else
    echo "FAIL  $label"; tail -5 /tmp/dbtest.log; fail=1
  fi
}

run "SINTAX FASTA"                          taxonomy_db=tests/mock/sintax.fasta
run "SILVA native FASTA"                    taxonomy_db=$DB/silva_native.fasta
run "SILVA native FASTA (gzip)"             taxonomy_db=$DB/silva_native.fasta.gz
run "QIIME: FASTA + taxonomy TSV (d__)"     taxonomy_db=$DB/qiime_seqs.fasta taxonomy_map=$DB/qiime_taxonomy.tsv
run "QIIME: Greengenes-style (k__)"         taxonomy_db=$DB/qiime_seqs.fasta taxonomy_map=$DB/qiime_taxonomy_gg.tsv
run "QIIME 1 style (D_0__)"                 taxonomy_db=$DB/qiime_seqs.fasta taxonomy_map=$DB/qiime_taxonomy_qiime1.tsv
run "QIIME: plain positional lineage"       taxonomy_db=$DB/qiime_seqs.fasta taxonomy_map=$DB/qiime_taxonomy_plain.tsv
run "QIIME 2 .qza + .qza"                   taxonomy_db=$DB/qiime_seqs.qza taxonomy_map=$DB/qiime_taxonomy.qza
if [ -f tests/mock/kraken_db/hash.k2d ]; then
  run "Kraken2 database"                    taxonomy_db=tests/mock/kraken_db
else
  echo "SKIP  Kraken2 database (run: pixi run -e kraken build-mock-kraken-db)"
fi
exit $fail
