#!/bin/bash
set -eu
S=$1;D=$2
mkdir -p "$D/libR"
export R_MAKEVARS_USER="$S/Makevars.r46"
test -f "$(R RHOME)/lib/libgfortran.5.dylib"
cp -R "$S/catmech" "$D/catSource"
# Compile from source. Never read a cached .so
test ! -e "$D/catSource/src/catmech.so"
/usr/local/bin/R CMD INSTALL --no-multiarch --preclean --library="$D/libR" "$D/catSource"
Rscript --vanilla -e 'library(catmech);library(TDA);stopifnot(startsWith(find.package("catmech"),Sys.getenv("R_LIBS_USER")),as.character(packageVersion("catmech"))=="1.0.2",as.character(packageVersion("TDA"))=="1.9.4");print(sessionInfo());write.csv(installed.packages()[,c("Package","Version","Built")],"Rpackages.csv",row.names=FALSE)'
