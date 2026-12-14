#!/bin/bash
set -eu
X=$1;K=$(cd "$(dirname "$0")" && pwd)
py="$X/tools/env/bin/python";w="$X/compute";s="$X/sources/src6"
"$py" -B "$K/stage.py" "$X" src6 hull.py
/bin/bash "$K/exec.sh" "$X" envelope -- "$py" -Bu "$s/hull.py" "$w/study/main" "$w/envelope.json"
