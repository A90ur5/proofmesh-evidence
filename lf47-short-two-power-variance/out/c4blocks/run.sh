#!/bin/bash
# C4a / C4b block upper bounds: one c4blk run per block [m0,m1] (weights and range of m1, threshold H(m0)).
# usage: ./run.sh THREADS   (expects ./c4blk and extras_c4blk.txt in the current directory; outputs blk_<m0>_<m1>.out/.err)
T=${1:-30}
for pair in "256 266" "267 278" "279 291" "292 305" "306 320" "321 336" "337 354" "355 373" "374 394" "395 417" \
            "418 442" "443 469" "470 499" "500 511" "512 573" "574 642" "643 719" "720 805" "806 902" "903 1023:536870912"; do
  P=268435456; case $pair in *:*) P=${pair#*:}; pair=${pair%:*};; esac   # last block: primes < 2^29 (smaller pair terms U2, G2)
  set -- $pair; m0=$1; m1=$2
  [ -s blk_${m0}_${m1}.out ] && continue
  echo "start [$m0,$m1] $(date -u +%FT%TZ)"
  H0M=$m0 ./c4blk $m1 $P extras_c4blk.txt $T > blk_${m0}_${m1}.tmp 2> blk_${m0}_${m1}.err && mv blk_${m0}_${m1}.tmp blk_${m0}_${m1}.out
  echo "end [$m0,$m1] rc=$? $(date -u +%FT%TZ)"
done
echo ALLDONE
