#!/bin/bash
set -eu
X=$1
k=$(cd "$(dirname "$0")" && pwd)
py="$X/tools/env/bin/python"
w="$X/compute";s="$X/sources/src1"
"$py" -B "$k/stage.py" "$X" src1 raw.sh local.py contract.json cohort.py second.py reconcile.py partition.py collapse.cpp independent.cpp fetch.py blocks.py
"$py" -B "$k/stage.py" "$X" count_inputs
/bin/bash "$k/exec.sh" "$X" raw -- /bin/bash "$s/raw.sh" "$py" "$s" "$w"
