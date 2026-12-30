#!/usr/bin/env bash
# Build and test an installable source archive outside the source tree.
set -uo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)" || exit 1
# The installed vignette must read the same data as the repository demo.
data="$root/timecoursePatterns/inst/extdata"
gzip -dc "$data/tcell-counts.tsv.gz" | cmp - "$root/demo/counts.tsv" || exit 1
cmp "$data/tcell-samples.tsv" "$root/demo/samplesheet.tsv" || exit 1

out="$(mktemp -d "${TMPDIR:-/tmp}/timecoursePatterns.XXXXXXXX")" || exit 1
echo "Build and check directory $out"
cd "$out" || exit 1
export TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
R CMD build "$root/timecoursePatterns" || exit 1
R CMD check --no-manual timecoursePatterns_*.tar.gz || exit 1
grep -q '^Status: OK' timecoursePatterns.Rcheck/00check.log
