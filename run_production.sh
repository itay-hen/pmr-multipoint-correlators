#!/bin/sh
# usage: run_production.sh <binary>; build first: cc -O3 -march=native -ffast-math -o manyspin manyspin.c -lm
# columns thermal: batch freq Re Im |x|^2 (word) Re Im |x|^2 (path) max|x| mean_q sec_word sec_path
# columns direct : batch freq Re Im |x|^2 Z/2^N max|x| closed_fraction
B=$1
run(){ for s in $(seq 1 16); do "$B" $1 $2 $3 $4 $5 $6 $7 $8 $9 $((1000*$2+s)) > results/raw_$1_N$2_s$s.txt & done; wait; }
for N in 4 6 8 16 32 64; do run t $N 2 1 .5 2 10 10000 5; done
for N in 4 6 8; do run d $N .5 1 0 .5 10 2000000 0; done
# independent event-time-only reference with new seeds (columns 3-5 and max|x| are zero)
runp(){ for s in $(seq 1 16); do "$B" p $1 2 1 .5 2 10 $2 5 $((900000+1000*$1+s)) > results/raw_p_N$1_s$s.txt & done; wait; }
runp 8 1000000; runp 16 500000; runp 32 300000; runp 64 200000
# second, independent N=64 walk run, pooled with the first
for s in $(seq 1 16); do "$B" t 64 2 1 .5 2 10 10000 5 $((700000+s)) > results/raw_u_N64_s$s.txt & done; wait
