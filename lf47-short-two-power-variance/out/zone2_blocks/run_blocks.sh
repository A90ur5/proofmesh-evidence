#!/bin/bash
# B5 block upper bounds for zone2: weights at m1, H fixed to H(m0). One line per block in blk<m1>.out.
T=${1:-28}
for pair in "450 499" "513 690" "691 930" "931 1023"; do
  set -- $pair; m0=$1; m1=$2
  [ -s blk$m1.out ] && continue
  echo "start block [$m0,$m1] $(date -u +%FT%TZ)"
  B5_H0M=$m0 ./b5ub2blk $m1 $m1 268435456 pf34.txt $T > blk$m1.tmp 2> blk$m1.err && mv blk$m1.tmp blk$m1.out
  echo "end block [$m0,$m1] rc=$? $(date -u +%FT%TZ)"
done
echo ALLDONE
