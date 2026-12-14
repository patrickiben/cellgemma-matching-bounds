#!/bin/bash
set -eu
K=$(cd "$(dirname "$0")" && pwd)
X=$1; label=$2; shift 2
py="$X/tools/env/bin/python"
"$py" -B "$K/record.py" "$X/log/$label" "$py" -I -B "$K/restrict.py" "$X" "$label" "$X/sources" "$@" 
