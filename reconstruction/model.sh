#!/bin/bash
set -eu
X=$1;K=$(cd "$(dirname "$0")" && pwd)
py="$X/tools/env/bin/python";w="$X/compute";s="$X/sources/src2"
"$py" -B "$K/stage.py" "$X" src2 local.py cohort.py fetch.py blocks.py partition.py ple.py backend.py infer.py extract.py
"$py" -B "$K/stage.py" "$X" weights
/bin/bash "$K/exec.sh" "$X" lookup -- "$py" -Bu "$s/ple.py" "$w/weights" "$w/weights"
test -s "$w/study/cohort_checks.json"
/bin/bash "$K/exec.sh" "$X" primary -- "$py" -Bu "$s/extract.py" "$w" main
