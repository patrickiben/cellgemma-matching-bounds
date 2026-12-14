#!/bin/bash
set -eu
py=$1;src=$2;w=$3
cd "$w"
mkdir study data bin
cp count_inputs/{cellmeta.gz,genemeta.gz,immune.json} data/
mkdir -p data/official/decoders/parse
cp count_inputs/official/decoders/parse/mean_delta_global.json data/official/decoders/parse/
cp "$src/contract.json" study/
for tool in collapse independent;do
  /usr/bin/clang++ -O3 -std=c++17 "$src/$tool.cpp" -lz -o "$w/bin/$tool"
done
"$py" -Bu "$src/partition.py" "$w/data" "$w/study/split.json"
"$py" -Bu "$src/cohort.py" "$w/data" "$w/data/mtx" "$w/bin/collapse"
"$py" -Bu "$src/second.py" "$w/data" "$w/data/independent" "$w/bin/independent"
"$py" -Bu "$src/reconcile.py" "$w/data" "$w/study/cohort_checks.json"
