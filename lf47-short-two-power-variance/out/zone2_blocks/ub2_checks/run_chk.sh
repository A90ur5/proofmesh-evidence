#!/bin/bash
./ub2_st 256 270 67108864 pf34.txt 10 > c26.out 2> c26.err; echo "c26 rc=$?" >> chk.log
./ub2_st 256 270 268435456 pf34.txt 10 > c28.out 2> c28.err; echo "c28 rc=$?" >> chk.log
echo DONE >> chk.log
