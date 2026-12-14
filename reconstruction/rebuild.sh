#!/bin/bash
set -euo pipefail
umask 077
k=$(cd "$(dirname "$0")" && pwd -P)
stop_rebuild() { printf "%s\n" "$1" >&2; exit 2; }
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
if [[ $# == 1 && $1 == --check ]]; then
  exec uv run --offline --no-project --python 3.13.14 python -IB "$k/preflight.py"
fi
if [[ $# == 2 && $1 == --verify ]]; then
  run=$2
  exec "$run/tools/env/bin/python" -IB "$k/preflight.py" verify "$run/roots"
fi
if [[ $# == 3 && $1 == --audit ]]; then
  run=$2
  dest=$3
  [[ $run == /* && $dest == /* && ! -e "$dest" && ! -L "$dest" ]] || stop_rebuild "audit requires an absolute run and an unused absolute destination"
  [[ "$(cd "$run" && pwd -P)" = "$run" ]] || stop_rebuild "audit input must be a canonical directory"
  [[ "$(cd "$(dirname "$dest")" && pwd -P)/$(basename "$dest")" = "$dest" ]] || stop_rebuild "audit destination must be canonical"
  [[ ( $dest != "$run"/* || $dest == "$run"/controls/* ) && $dest != "$run-reader"/* ]] || stop_rebuild "write audit results outside retained evidence"
  py=$run/tools/env/bin/python
  "$py" -IB "$k/preflight.py" verify "$run/roots"
  "$py" -IBS "$k/check_release.py" "$run-reader/plan.json" "$run-reader/members" --run "$run"
  "$py" -Bu "$k/challenge.py" "$run" "$dest"
  "$py" -B "$k/paper.py" "$run" | tee "$dest/paper.txt"
  exit 0
fi
if [[ $# -ne 2 || ( "$1" != --fetch && "$1" != --from=* ) ]];then
  echo "Use --fetch /new/run, --from=/verified/roots /new/run, --verify /existing/run, --audit /existing/run /new/verification, or --check" >&2;exit 2
fi
x=$2
[[ $x = /Volumes/*/* && ! -e "$x" && ! -L "$x" && ! -e "$x-reader" && ! -L "$x-reader" ]] || stop_rebuild "use two unused output paths on a mounted volume"
[[ "$(cd "$(dirname "$x")" && pwd -P)/$(basename "$x")" = "$x" ]] || stop_rebuild "use a canonical output path"
[[ $(uname -m) == arm64 && $(uname -s) == Darwin ]] || stop_rebuild "the full build requires Apple Silicon and macOS"
test -x /usr/bin/sandbox-exec
test -x /usr/local/bin/Rscript
command -v uv
test "$(df -Pk "$(dirname "$x")" | tail -1 | awk '{print $4}')" -gt 68157440
/bin/bash "$k/rebuild.sh" --check
/usr/local/bin/Rscript --vanilla -e 'stopifnot(getRversion()=="4.6.0",packageVersion("TDA")=="1.9.4", packageVersion("jsonlite")=="2.0.0")'
mkdir "$x"
mkdir "$x"/{tools,compute,log,profiles,sources,roots}
python3 -B "$k/record.py" "$x/log/environment" /bin/bash "$k/setup.sh" "$x"
py=$x/tools/env/bin/python
(cd "$x/tools/wheels" && shasum -a 256 -c "$k/wheels.sha256")
runstage() {
 local tag=$1
 shift
 "$py" -B "$k/record.py" "$x/log/$tag" "$@"
}
cp "$k/deny.py" "$x/sources/"
echo 'reference access must be denied' > "$x/forbidden"
if [[ "$1" == --fetch ]]; then
 mkdir "$x/roots/official" "$x/roots/viewer"
 cp "$k/model-index.json" "$x/roots/official/files.json"
 runstage acquire "$py" -Bu "$k/get.py" "$x/roots" meta matrix 1 2 3 rest 16h 40h 5d low
else
 runstage acquire "$py" -IB "$k/preflight.py" copy "${1#--from=}" "$x/roots"
fi
runstage verify "$py" -IB "$k/preflight.py" verify "$x/roots"
/bin/bash "$k/exec.sh" "$x" deny -- "$py" -B "$x/sources/deny.py" "$x/forbidden" "$x/roots/immune.json"
runstage main /bin/bash "$k/first.sh" "$x"
runstage toolsR /bin/bash "$k/installR.sh" "$x"
runstage earlyDesign /bin/bash "$k/pre.sh" "$x"
runstage model /bin/bash "$k/model.sh" "$x"
runstage variant /bin/bash "$k/subset.sh" "$x"
/bin/bash "$k/exec.sh" "$x" additional -- "$py" -Bu "$x/sources/src2/extract.py" "$x/compute" view
test -s "$x/log/primary.exit"
test -s "$x/log/additional.exit"
runstage analysis_main /bin/bash "$k/post.sh" "$x" main
runstage analysis_view /bin/bash "$k/post.sh" "$x" view
runstage joint /bin/bash "$k/envelope.sh" "$x"
runstage links "$py" -B "$k/reader_flow.py" "$x" "$x-reader"
runstage negative "$py" -B "$k/challenge.py" "$x" "$x/tests"
runstage paper "$py" -B "$k/paper.py" "$x"
cat "$x/log/paper.out"
