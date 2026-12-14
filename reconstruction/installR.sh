#!/bin/bash
set -eu
X=$1; K=$(cd "$(dirname "$0")" && pwd); cd "$K"
"$X/tools/env/bin/python" -B "$K/stage.py" "$X" srcR2 Makevars.r46 buildR.sh catmech/DESCRIPTION catmech/LICENSE catmech/NAMESPACE catmech/R/*.R catmech/src/{Makevars,init.cpp,marginal.cpp}
/bin/bash "$K/exec.sh" "$X" Rtools2 -- /bin/bash "$X/sources/srcR2/buildR.sh" "$X/sources/srcR2" "$X/compute"
