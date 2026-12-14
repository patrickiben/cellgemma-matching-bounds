#!/bin/bash
set -euo pipefail
root=$1
here=$(cd "$(dirname "$0")" && pwd)
export UV_CACHE_DIR="$root/tools/uv-cache" TMPDIR="$root/tools/tmp" UV_LINK_MODE=copy
mkdir -p "$TMPDIR" "$root/tools/wheels"
uv --version
uv venv --python 3.13.14 "$root/tools/env"
py=$root/tools/env/bin/python
"$py" --version
uvx --python "$py" pip download --no-cache-dir --no-deps --only-binary=:all: -r "$here/requirements-mac.txt" -d "$root/tools/wheels"
cd "$root/tools/wheels"
shasum -a 256 *.whl > "$root/tools/wheels.sha256"
uv pip install --no-index --find-links "$PWD" --python "$py" --no-deps -r "$here/requirements-mac.txt"
uv pip check --python "$py"
uv pip freeze --python "$py" | LC_ALL=C sort > "$root/tools/frozen.txt"
LC_ALL=C sort "$here/requirements-mac.txt" | diff - "$root/tools/frozen.txt"
sw_vers
uname -mrs
clang++ --version
