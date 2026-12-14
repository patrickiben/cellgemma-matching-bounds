#!/bin/bash
# Refit and certify the attribution results on a completed study tree.
set -euo pipefail
umask 077
test "$#" -eq 2 || { echo "Usage: /bin/bash analyze.sh /absolute/study /new/absolute/analysis" >&2; exit 2; }
study=$1
out=$2
root=$(cd "$(dirname "$0")" && pwd -P)
code="$root/analysis"
py="$study/tools/env/bin/python"
w="$study/compute"
[[ "$study" == /* && "$out" == /* && "$out" != "$study"/* && "$out" != "$root"/* && ! -e "$out" && ! -L "$out" ]]
[[ $(cd "$study" && pwd -P) == "$study" && "$(cd "$(dirname "$out")" && pwd -P)/$(basename "$out")" == "$out" ]]
[[ -s "$w/study/view/verified.json" && -s "$w/envelope.json" && -s "$w/calculation/stats.json" ]]
export LC_ALL=C OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
test "$(shasum -a256 "$code/launch.py" | cut -d' ' -f1)" = 23b273886e1a3f58c9baf8af7514b06b1405398d8dd7f7c302fe8e8979f4f301
test "$(shasum -a256 "$code/check_paths.py" | cut -d' ' -f1)" = c10ccbdf6c5281cf7ff9989986ebe07f4d91b018c26e8cc31d262e203b4ec392
mkdir "$out"
cd "$out"
run_stage() {
 local slug=$1 name=$2 digest=$3
 shift 3
 local entry="$code/$name.py"
 local rc=0
 local -a checks argv extra
 checks=(--input 1 --output 2)
 extra=()
 if [ "$#" -eq 3 ]; then checks+=(--input 3); extra=(--protect trial_root); fi
 if [ "$name" = verify_bounds ]; then extra=(--protect refit_root); fi
 argv=("$entry" "$@")
 "$py" -IB "$code/check_paths.py" "${checks[@]}" -- "${argv[@]}" > "$out/$slug.paths"
 "$py" -IB "$code/launch.py" --reviewed "$entry" "$digest" --record "$out/$slug.dispatch" \
   --protect source_root --protect output_root ${extra[@]+"${extra[@]}"} -- "${argv[@]}" > "$out/$slug.stdout" 2>"$out/$slug.stderr" || rc=$?
 printf '%s\n' "$rc" > "$out/$slug.exit"
 if [ "$rc" -ne 0 ]; then cat "$out/$slug.stderr" >&2; exit "$rc"; fi
 echo "$slug verified"
}
run_stage refit replacement 3c1dc249338ef496ba17866c5aa4d22b8fce7bd1593e353a48cb9452b093a7ed "$w" "$out/refit"
run_stage paths linkage 102ff623cea1561423bc41bf950bcd697ffc1c7cc9d93a5546adc15bf51717f7 "$w" "$out/paths" "$out/refit"
mkdir "$out/witness"
for part in main view; do
 cp "$w/study/$part/decisions.csv" "$out/witness/$part.csv"
 cp "$out/paths/$part.json" "$out/witness/$part.json"
done
run_stage bounds verify_bounds 1b10eb89d2e85776db386ec9ba0ef7fcb34d14ad321791a5abfb1c8c3bbc9cd5 "$out/witness" "$out/bounds" "$out/refit"
run_stage counts count_switches fda9278ea277346c09e4babd66a70239fbe0a4089f54c7540a7012e3305d1085 "$out/witness" "$out/counts"
for part in main view; do cp "$out/counts/$part.json" "$out/witness/count-$part.json"; done
run_stage counter verify_counts aa2e543919a201744f2dfe6c9ce467f0312977ae6ada8d7f8e2db2aafbcd4f97 "$out/witness" "$out/counter" "$out/refit"
run_stage qc qc a0742f5159b97493b1faba630b46bf644d8ca8549a395ddacf92ff4778736eab "$w" "$out/qc"
cat "$out/bounds.stdout" "$out/counts.stdout"
