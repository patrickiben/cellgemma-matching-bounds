#!/bin/bash
set -eu
X=$1;K=$(cd "$(dirname "$0")" && pwd)
py="$X/tools/env/bin/python";w="$X/compute";s="$X/sources/src3"
"$py" -B "$K/stage.py" "$X" src3 local.py cohort.py fetch.py blocks.py viewer.py download_obs.py join_views.py rules.py count.py
"$py" -B "$K/stage.py" "$X" view_inputs
/bin/bash "$K/exec.sh" "$X" views -- "$py" -Bu "$s/viewer.py" "$w"
/bin/bash "$K/exec.sh" "$X" link -- "$py" -Bu "$s/join_views.py" "$w/data" "$w/study" "$w/study/membership.json"
/bin/bash "$K/exec.sh" "$X" recount -- "$py" -Bu "$s/count.py" "$w/data" "$w/study" "$w/study" "$w/bin"
