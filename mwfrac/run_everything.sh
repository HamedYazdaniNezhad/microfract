#!/bin/sh
# All cases on two cores, then the held-load heating cases.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 run_all.py 0 2 > log_0.txt 2>&1 &
python3 run_all.py 1 2 > log_1.txt 2>&1 &
wait
(for a in "end 0.2 soft" "end 0.2 const" "end 0.3 soft"; do python3 heating.py $a; done) > log_h1.txt 2>&1 &
(for a in "rve 0.5 soft" "rve 0.5 const"; do python3 heating.py $a; done) > log_h2.txt 2>&1 &
wait
echo ALL DONE > log_done.txt
