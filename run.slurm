#!/bin/bash
#SBATCH -J wee0
#SBATCH -p G1Part_sce
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -o test.out
#SBATCH -e test.err
cd /es01/paratera/sce2932/wtc/wigner_final/ddk6/ee0
echo 'enter'
make
echo 'compiled'
./run &
wait
echo 'DONE'
