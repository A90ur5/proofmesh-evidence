#!/usr/bin/env bash
# Re-run the exhaustive sweep and compare every chunk with our published per-chunk hashes.
#   ./run_sweep.sh [-j PROCS] [CHUNK...]     default: all 250 chunks, PROCS = nproc
# Cost: about 23 ms per centre u on one core, so the full sweep (1,562,500 centres) takes about 10-15 core-hours
# (about 1 hour on 16 cores). Single chunks (6,250 centres, about 2-3 min each) are fine for spot checks.
set -euo pipefail
cd "$(dirname "$0")"
J=$(nproc); while getopts "j:" o; do case $o in j) J=$OPTARG;; *) exit 2;; esac; done; shift $((OPTIND-1))
[ $# -ge 1 ] && CH="$*" || CH=$(seq 0 249)
gcc -O2 -o cover src/cover.c
mkdir -p chunks
printf '%s\n' $CH | xargs -P "$J" -I{} bash -c 'a=$(( {} * 7813 )); b=$(( a + 7813 )); [ $b -gt 1953125 ] && b=1953125; ./cover $a $b chunks/c{}.bin > chunks/c{}.txt 2> chunks/c{}.err'
fail=0
for c in $CH; do
  grep -q "maxbad=0 " chunks/c$c.txt || { echo "chunk $c: BAD CLASSES FOUND"; cat chunks/c$c.txt; fail=1; }
  grep -q " chunks/c$c.bin\$" results/CHUNK_SHA256SUMS && (grep " chunks/c$c.bin\$" results/CHUNK_SHA256SUMS | sha256sum -c --quiet -) || { echo "chunk $c: records differ from published"; fail=1; }
done
[ $fail = 0 ] && echo "all $(echo $CH | wc -w) chunks: maxbad=0 and records identical to results/CHUNK_SHA256SUMS"
exit $fail
