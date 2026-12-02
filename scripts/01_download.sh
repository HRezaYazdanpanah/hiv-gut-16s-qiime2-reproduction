#!/usr/bin/env bash
# Download all PRJNA1208265 FASTQs from ENA and verify MD5 (resumable, up to 4 rounds).
# Usage: bash scripts/01_download.sh data/meta/ena_runs.tsv data/raw
# ena_runs.tsv columns: 9 = fastq_ftp, 10 = fastq_md5 (ENA filereport)
set -uo pipefail
TSV="$1"; OUT="$2"; mkdir -p "$OUT"

tail -n +2 "$TSV" | awk -F'\t' '{n=split($9,u,";"); split($10,m,";"); for(i=1;i<=n;i++) print u[i]"\t"m[i]}' > "$OUT/urls_md5.tsv"
awk -F'\t' '{n=split($1,p,"/"); print $2"  "p[n]}' "$OUT/urls_md5.tsv" > "$OUT/md5_expected.txt"
N=$(wc -l < "$OUT/md5_expected.txt")
echo "[$(date)] files expected: $N"

for round in 1 2 3 4; do
  # list files that are missing or fail MD5
  ( cd "$OUT" && md5sum -c md5_expected.txt 2>/dev/null | grep -v ': OK$' | sed 's/: FAILED.*//' ) > "$OUT/todo.txt"
  n_todo=$(wc -l < "$OUT/todo.txt")
  echo "[$(date)] round $round: $n_todo files missing or failing MD5"
  [ "$n_todo" -eq 0 ] && break
  # a complete-but-wrong file cannot be fixed by resuming: delete and refetch
  while read -r f; do
    [ -f "$OUT/$f" ] && rm -f "$OUT/$f"
    awk -F'\t' -v f="$f" '{n=split($1,p,"/"); if (p[n]==f) print $1}' "$OUT/urls_md5.tsv"
  done < "$OUT/todo.txt" | xargs -P 2 -I{} wget -nv -c --tries=10 --waitretry=30 --timeout=120 -P "$OUT" "https://{}"
done

( cd "$OUT" && md5sum -c md5_expected.txt > md5_check.log 2>&1 )
echo "[$(date)] FINAL MD5 OK: $(grep -c ': OK$' "$OUT/md5_check.log") / $N"
grep -v ': OK$' "$OUT/md5_check.log" || echo "no MD5 failures"
