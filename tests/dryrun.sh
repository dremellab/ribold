#!/usr/bin/env bash
# Dry-run RIBOLD on dummy SE, PE and mixed sample sheets, plus SE with host + ERCC + KSHV.
# Usage: tests/dryrun.sh [se|pe|mixed|virus|all]   (default: all)
set -euo pipefail

PIPELINE_HOME="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BASE="/scratch/${USER}/ribold_dryrun"
which="${1:-all}"
case "$which" in
  se | pe | mixed | virus) layouts=("$which") ;;
  all) layouts=(se pe mixed virus) ;;
  *)
    echo "usage: $0 [se|pe|mixed|virus|all]" >&2
    exit 2
    ;;
esac

failed=0
for layout in "${layouts[@]}"; do
  wd="${BASE}/${layout}"
  fq="${BASE}/inputs_${layout}"
  rm -rf "$wd" "$fq"
  mkdir -p "$fq"
  for f in s1_R1 s1_R2 s2_R1; do
    echo -n "" | gzip -c > "$fq/${f}.fastq.gz"
  done
  sheet="$fq/samples.tsv"
  printf 'sampleName\tgroupName\tpath_to_R1\tpath_to_R2\n' > "$sheet"
  case "$layout" in
    se | virus)
      printf 's1\tg1\t%s\t\n' "$fq/s1_R1.fastq.gz" >> "$sheet"
      printf 's2\tg1\t%s\t\n' "$fq/s2_R1.fastq.gz" >> "$sheet"
      ;;
    pe)
      printf 's1\tg1\t%s\t%s\n' "$fq/s1_R1.fastq.gz" "$fq/s1_R2.fastq.gz" >> "$sheet"
      ;;
    mixed)
      printf 's1\tg1\t%s\t%s\n' "$fq/s1_R1.fastq.gz" "$fq/s1_R2.fastq.gz" >> "$sheet"
      printf 's2\tg1\t%s\t\n' "$fq/s2_R1.fastq.gz" >> "$sheet"
      ;;
  esac
  log="$fq/dryrun.log"
  refs=(-g hg38)
  [[ "$layout" == virus ]] && refs+=(-a ERCC -v NC_009333.1)
  if "$PIPELINE_HOME/ribold" -w "$wd" -m init "${refs[@]}" -s "$sheet" > "$fq/init.log" 2>&1 &&
    "$PIPELINE_HOME/ribold" -w "$wd" -m dryrun > "$log" 2>&1; then
    echo "DRYRUN OK: $layout ($log)"
  else
    echo "DRYRUN FAILED: $layout (see $fq/init.log and $log)" >&2
    failed=1
  fi
done
exit "$failed"
