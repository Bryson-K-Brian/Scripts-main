#!/usr/bin/env bash
# End-to-end test of the non-16S marker presets on synthetic data. From the project root:
#   (cd tests && python make_mock_markers.py)
#   bash tests/test_markers.sh            # all markers (about 3 min each), or:  bash tests/test_markers.sh coi its
set -uo pipefail
cd "$(dirname "$0")/.."
fail=0
for m in "${@:-coi coi_leray its 12s 18s}"; do
  for m in $m; do
    d=tests/mock_markers/$m
    echo "== $m"
    rm -rf results logs .snakemake tmp
    if pixi run run results/report.html --config reads_dir=$d/reads sample_sheet=$d/samples.csv \
         taxonomy_db=$d/db.fasta marker=$m min_sample_depth=100 min_cluster_size=3 group_column=group > /tmp/marker_$m.log 2>&1; then
      pixi run --frozen python tests/check_marker.py $m || fail=1
    else
      echo "  FAIL  pipeline run (see /tmp/marker_$m.log)"; tail -5 /tmp/marker_$m.log; fail=1
    fi
  done
done
exit $fail
