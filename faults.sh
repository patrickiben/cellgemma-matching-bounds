#!/bin/bash
# Four deliberate failures on copies only. Requires a completed finish.sh run.
set -euo pipefail
umask 077
test "$#" -eq 3 || { echo "Usage: /bin/bash faults.sh /study /report /new/failures" >&2;exit 2; }
root=$(cd "$(dirname "$0")" && pwd -P)
code="$root/analysis"
study=$1
report=$2
dest=$3
py="$study/tools/env/bin/python"
src="$study/compute"
[[ "$study" == /* && "$report" == /* && "$dest" == /* && "$dest" != "$report"/* && "$dest" != "$study"/* && "$dest" != "$root"/* && ! -e "$dest" && ! -L "$dest" ]]
[[ $(cd "$study" && pwd -P) == "$study" && $(cd "$report" && pwd -P) == "$report" && "$(cd "$(dirname "$dest")" && pwd -P)/$(basename "$dest")" == "$dest" ]]
cmp "$report/tables/RESULTS.json" "$root/RESULTS.json"
export LC_ALL=C VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONHOME PYTHONPATH PYTHONOPTIMIZE
test "$(shasum -a256 "$code/launch.py" | cut -d' ' -f1)" = 23b273886e1a3f58c9baf8af7514b06b1405398d8dd7f7c302fe8e8979f4f301
test "$(shasum -a256 "$code/check_paths.py" | cut -d' ' -f1)" = c10ccbdf6c5281cf7ff9989986ebe07f4d91b018c26e8cc31d262e203b4ec392
mkdir "$dest"
cd "$dest"
expect_failure() {
 local tag=$1 expected=$2 name=$3 sig=$4
 shift 4
 local entry="$code/$name.py"
 local rc=0
 local -a extra args tests
 args=("$entry" "$@")
 tests=(--input 1 --output 2)
 extra=()
 if [[ $# == 3 ]];then tests+=(--input 3);extra=(--protect trial_root);fi
 "$py" -IB "$code/check_paths.py" "${tests[@]}" -- "${args[@]}" >"$tag.paths"
 "$py" -IB "$code/launch.py" --reviewed "$entry" "$sig" --record "$dest/$tag.dispatch" \
   --protect source_root --protect output_root ${extra[@]+"${extra[@]}"} -- "${args[@]}" >"$tag.stdout" 2>"$tag.stderr" || rc=$?
 printf '%s\n' "$rc" >"$tag.exit"
 test "$rc" -ne 0 && test -s "$tag.dispatch" && test ! -e "$dest/$tag-result/main.json" || exit 1
 tail -1 "$tag.stderr" | grep -F "$expected" >/dev/null
 echo "Rejected $tag"
}
for kind in absent wrong altered;do
 dir="$dest/$kind"
 mkdir -p "$dir/study/main"
 cp "$src/study/split.json" "$src/study/contract.json" "$dir/study/"
 cp "$report/attribution/refit/main.json" "$dir/main.json"
 problem='ValueError: input mismatch study/main/features.npz'
 case "$kind" in
 absent) problem="FileNotFoundError: [Errno 2] No such file or directory: '$dir/study/main/features.npz'";;
 wrong) cp "$src/study/view/features.npz" "$dir/study/main/features.npz";;
 altered) cp "$src/study/main/features.npz" "$dir/study/main/features.npz";printf 'x' >>"$dir/study/main/features.npz";;
 esac
 expect_failure "$kind" "$problem" replacement 3c1dc249338ef496ba17866c5aa4d22b8fce7bd1593e353a48cb9452b093a7ed "$dir" "$dest/$kind-result"
done
mkdir signed
cp "$report/attribution/refit/view.json" signed/
jq '.[8].replace["1"] *= -1' "$report/attribution/refit/main.json" >signed/main.json
expect_failure signed 'AssertionError: substitution sign' linkage 102ff623cea1561423bc41bf950bcd697ffc1c7cc9d93a5546adc15bf51717f7 "$src" "$dest/signed-result" "$dest/signed"

