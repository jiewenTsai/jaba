#!/bin/bash
# 依序跑六個情境，各 50 組種子；一次一個行程，避免同時吃記憶體
cd "$(dirname "$0")"
for m in glmm 2pl_sr 2pl_lap lca lca8 crossed; do
  Rscript stress.R $m 50 > stress_$m.log 2>&1
done
echo ALL DONE
