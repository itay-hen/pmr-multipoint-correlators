#!/bin/sh
# usage: run_tagged.sh <binary>; build first: cc -O3 -march=native -ffast-math -o tagged tagged.c -lm
B=$1
run(){ for s in $(seq 1 16); do "$B" $1 2 1 .5 2 10 $2 5 $((1600000+1000*$1+s)) > results/raw_g_N$1_s$s.txt & done; wait; }
run 4 200000; run 6 200000; run 8 200000; run 16 200000; run 32 100000; run 64 100000
