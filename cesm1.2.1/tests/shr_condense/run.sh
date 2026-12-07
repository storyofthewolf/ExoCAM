#!/bin/sh
# Compile the shared exoplanet_mod and shr_condense_mod with gfortran and run
# test_shr_condense (the CO2 frost update's conservation guarantees).
#   sh cesm1.2.1/tests/shr_condense/run.sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
share=$here/../../SourceMods/src.share
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
FC=${FC:-gfortran}
FFLAGS="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall -Wno-unused-variable"
$FC $FFLAGS -c "$here/shr_kind_mod.F90"
$FC $FFLAGS -c "$share/exoplanet_mod.F90"
$FC $FFLAGS -c "$share/shr_condense_mod.F90"
$FC $FFLAGS -o test_shr_condense "$here/test_shr_condense.F90" \
    shr_kind_mod.o exoplanet_mod.o shr_condense_mod.o
./test_shr_condense
