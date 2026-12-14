#!/bin/bash
# Run after reconstruction/rebuild.sh. Never overwrite evidence.
set -euo pipefail
umask 077
test "$#" -eq 2 || { echo "Usage: /bin/bash finish.sh /absolute/study /absolute/new-report" >&2;exit 2; }
root=$(cd "$(dirname "$0")" && pwd -P)
study=$1
dest=$2
export LC_ALL=C OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
[[ "$study" == /* && "$dest" == /* && "$dest" != "$study"/* && "$dest" != "$root"/* && ! -e "$dest" && ! -L "$dest" ]]
[[ $(cd "$study" && pwd -P) == "$study" && "$(cd "$(dirname "$dest")" && pwd -P)/$(basename "$dest")" == "$dest" ]]
py="$study/tools/env/bin/python"
code="$root/analysis"
test -x "$py"
test -s "$study/log/paper.out"
test -s "$study-reader/plan.json"
check_file() {
 test "$(shasum -a256 "$1"|cut -d' ' -f1)" = "$2" || { echo "Hash mismatch for $1" >&2;exit 1; }
}
check_file "$root/analyze.sh" cec2356780ed2b8ae1c689b502edb5945f11bf17fd1dd3f3db0ad75dad53a709
check_file "$root/results.py" eff88ae20d4180f2525a8bace9434da37f1874787a1a91a91d19593c24859ad7
check_file "$root/CellGemma_matching_preprint.tex" 96ef5a4675d8416073a86129c8013121b34feb26980bf28948c509ac29f69a2a
check_file "$code/launch.py" 23b273886e1a3f58c9baf8af7514b06b1405398d8dd7f7c302fe8e8979f4f301
check_file "$code/check_paths.py" c10ccbdf6c5281cf7ff9989986ebe07f4d91b018c26e8cc31d262e203b4ec392
mkdir "$dest"
cd "$dest"
/bin/bash "$root/analyze.sh" "$study" "$dest/attribution" | tee attribution.log
readout=("$root/results.py" "$study/compute" "$dest/tables" "$dest/attribution")
"$py" -IB "$code/check_paths.py" --input 1 --output 2 --input 3 -- "${readout[@]}" >tables.paths
rc=0
"$py" -IB "$code/launch.py" --reviewed "$root/results.py" eff88ae20d4180f2525a8bace9434da37f1874787a1a91a91d19593c24859ad7 \
  --record "$dest/tables.dispatch" --protect source_root --protect trial_root --protect output_root -- "${readout[@]}" >tables.stdout 2>tables.stderr || rc=$?
printf '%s\n' "$rc" >tables.exit
if [[ $rc != 0 ]];then cat tables.stderr >&2;exit "$rc";fi
cat tables.stdout
cmp tables/RESULTS.json "$root/RESULTS.json"
echo "Recomputed results equal the reference report."

