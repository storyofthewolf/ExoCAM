#!/bin/sh
# Compile shr_orb_exo_day, cut from the shared shr_orb_mod, against a stub
# exo_porb, and run test_shr_orb_exo_day for several orbital periods.
#   sh cesm1.2.1/tests/shr_orb_exo_day/run.sh
set -eu
here=$(cd "$(dirname "$0")" && pwd)
share=$here/../../SourceMods/src.share
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
FC=${FC:-gfortran}
FFLAGS="-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -Wall -Wno-unused-variable"
{
  echo 'module orb_exo_day_cut'
  echo '  use shr_kind_mod'
  echo '  use exoplanet_mod, only: exo_porb'
  echo '  implicit none'
  echo 'contains'
  sed -n '/^real(SHR_KIND_R8) FUNCTION shr_orb_exo_day/,/^END FUNCTION shr_orb_exo_day/p' "$share/shr_orb_mod.F90"
  echo 'end module orb_exo_day_cut'
} > orb_exo_day_cut.F90
grep -q 'END FUNCTION shr_orb_exo_day' orb_exo_day_cut.F90
for porb in 365.0 687.0 10.5 1000.0; do
  echo "== exo_porb = $porb"
  $FC $FFLAGS -c "$here/../shr_condense/shr_kind_mod.F90"
  $FC $FFLAGS -DPORB="${porb}_SHR_KIND_R8" -c "$here/exoplanet_stub.F90"
  $FC $FFLAGS -c orb_exo_day_cut.F90
  $FC $FFLAGS -o test "$here/test_shr_orb_exo_day.F90" shr_kind_mod.o exoplanet_stub.o orb_exo_day_cut.o
  ./test
done
