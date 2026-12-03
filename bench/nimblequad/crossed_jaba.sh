#!/usr/bin/env bash
# 20 組資料，每組一個 R 程序，記憶體上限 12 GB
ulimit -v 12000000
for r in $(seq 1 20); do
  /usr/bin/time -f "rep $r maxrss %M KB elapsed %e" Rscript crossed_jaba.R "$r"
done
