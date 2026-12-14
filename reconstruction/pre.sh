#!/bin/bash
set -eu
X=$1; K=$(cd "$(dirname "$0")" && pwd)
py="$X/tools/env/bin/python";w="$X/compute";s="$X/sources/src4"
"$py" -B "$K/stage.py" "$X" src4 local.py fetch.py blocks.py cohort.py partition.py rules.py world.py experiment.py pre.py design.R
mkdir "$w/crt"
/bin/bash "$K/exec.sh" "$X" precalc -- "$py" -Bu "$s/pre.py" "$w/crt"
/bin/bash "$K/exec.sh" "$X" designs -- /usr/local/bin/Rscript --vanilla "$s/design.R" "$s" "$w/crt"
