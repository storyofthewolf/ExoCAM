#!/bin/sh
# install_namelists.sh -- assemble an ExoCAM config's namelists into a case.
#
# Usage:  install_namelists.sh CONFIG CASEDIR
#   CONFIG   a config under cesm1.2.1/configs/ that has a COMPONENTS file
#            (cam_aqua_fv, cam_land_fv, cam_mixed_fv)
#   CASEDIR  the case directory ($CASEROOT), after install_sourcemods.sh
#
# Two layers:
#   1. cesm1.2.1/namelist_files/            settings shared by every FV config
#   2. cesm1.2.1/configs/CONFIG/namelist_files/   the config's own lines:
#      surface inputs (IC, topography, grids, land files), ozone, orbit year
# A user_nl_* file present in both is written as the shared file followed by
# the config's lines. A variable set in both layers (or twice in one) is an
# error, not an override: each setting has exactly one home. A shared file is
# installed only if the config uses its component (COMPONENTS); other files
# (user_docn.streams.txt.som) come from the config alone and are copied as is.
#
# Checked before anything is written: duplicate variables, a config file for a
# component the config does not use, and ozone with too low a convection
# limit. Ozone (a prescribed_ozone_file that is not a zeroVMR file) makes a
# stratospheric inversion, and convection above it is numerically unstable:
# it requires exo_convect_plim >= 4000 Pa in the case's
# SourceMods/src.share/exoplanet_mod.F90, so install SourceMods first.
#
# Existing files in CASEDIR are overwritten; nothing is deleted.

set -eu

if [ $# -ne 2 ]; then
  echo "usage: $0 CONFIG CASEDIR" >&2
  exit 2
fi
config=$1
dest=$2

root=$(cd "$(dirname "$0")" && pwd)
shared=$root/namelist_files
cfgdir=$root/configs/$config
overlay=$cfgdir/namelist_files
complist=$cfgdir/COMPONENTS
plim_floor=4000

if [ ! -f "$complist" ]; then
  echo "ERROR: $complist not found; '$config' is not a shared-tree config." >&2
  exit 1
fi
if [ ! -d "$dest" ]; then
  echo "ERROR: case directory $dest does not exist." >&2
  exit 1
fi
comps=$(grep -v '^[[:space:]]*#' "$complist" | tr -s ' \t\n' ' ')

# The component a namelist file belongs to; empty for a non-namelist file.
component() {
  case $1 in
    user_nl_cam)  echo cam ;;
    user_nl_cpl)  echo drv ;;
    user_nl_cice) echo cice ;;
    user_nl_docn) echo docn ;;
    user_nl_clm|user_nl_rtm) echo clm ;;
    user_nl_*)    echo "?" ;;
    *)            echo "" ;;
  esac
}
uses() { case " $comps " in *" $1 "*) return 0 ;; *) return 1 ;; esac; }
# Variables set (not commented out) in a namelist file, lower case.
keys() { sed -n 's/^[[:space:]]*\([A-Za-z_][A-Za-z0-9_%]*\)[[:space:]]*=.*/\1/p' "$@" | tr 'A-Z' 'a-z'; }

# The files this config receives: shared ones for its components, plus its own.
files=
for f in "$shared"/user_nl_*; do
  [ -f "$f" ] || continue
  name=$(basename "$f")
  c=$(component "$name")
  uses "$c" && files="$files $name"
done
if [ -d "$overlay" ]; then
  for f in "$overlay"/*; do
    [ -f "$f" ] || continue
    name=$(basename "$f")
    c=$(component "$name")
    if [ "$c" = "?" ]; then
      echo "ERROR: $overlay/$name: unknown namelist file." >&2; exit 1
    fi
    if [ -n "$c" ] && ! uses "$c"; then
      echo "ERROR: $overlay/$name, but COMPONENTS does not list '$c'." >&2; exit 1
    fi
    case " $files " in *" $name "*) ;; *) files="$files $name" ;; esac
  done
fi

# Sources of one file (shared first, then the config's).
sources() {
  s=
  [ -f "$shared/$1" ] && uses "$(component "$1")" && s="$shared/$1"
  [ -f "$overlay/$1" ] && s="$s $overlay/$1"
  echo $s
}

# Each variable set once.
for name in $files; do
  [ -n "$(component "$name")" ] || continue
  dups=$(keys $(sources "$name") | sort | uniq -d)
  if [ -n "$dups" ]; then
    echo "ERROR: $name: set more than once across $(sources "$name"):" $dups >&2
    exit 1
  fi
done

# Ozone needs exo_convect_plim >= 4000 Pa.
case " $files " in *" user_nl_cam "*)
  ozfile=$(sed -n "s/^[[:space:]]*prescribed_ozone_file[[:space:]]*=[[:space:]]*['\"]\{0,1\}\([^'\" ]*\).*/\1/p" \
           $(sources user_nl_cam) | tail -1)
  case $ozfile in
    ''|*zeroVMR*) ;;
    *)
      exo=$dest/SourceMods/src.share/exoplanet_mod.F90
      if [ ! -f "$exo" ]; then
        echo "ERROR: $config prescribes ozone ($ozfile); its convection limit is read from" >&2
        echo "  $exo -- run install_sourcemods.sh first." >&2
        exit 1
      fi
      plim=$(sed -n 's/^[^!]*parameter[[:space:]]*::[[:space:]]*exo_convect_plim[[:space:]]*=[[:space:]]*\([^[:space:]!]*\).*/\1/p' "$exo" \
             | sed 's/_[A-Za-z0-9]*$//' | head -1)
      if [ -z "$plim" ] || ! awk -v p="$plim" -v f="$plim_floor" 'BEGIN { exit !(p + 0 >= f) }'; then
        echo "ERROR: $config prescribes ozone ($ozfile) but exo_convect_plim = ${plim:-?} Pa" >&2
        echo "  in $exo; ozone needs >= $plim_floor Pa (instructions/adding_oxygen_ozone.txt)." >&2
        exit 1
      fi
      ;;
  esac
  ;;
esac

n=0
for name in $files; do
  src=$(sources "$name")
  : > "$dest/$name.tmp"
  first=1
  for s in $src; do
    [ $first -eq 1 ] || echo >> "$dest/$name.tmp"
    cat "$s" >> "$dest/$name.tmp"
    first=0
  done
  mv "$dest/$name.tmp" "$dest/$name"
  n=$((n + 1))
done
echo "install_namelists: $config -> $dest ($n files:$files)"
