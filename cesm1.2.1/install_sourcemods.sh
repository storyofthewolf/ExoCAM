#!/bin/sh
# install_sourcemods.sh -- assemble an ExoCAM config's SourceMods into a case.
#
# Usage:  install_sourcemods.sh CONFIG DEST
#   CONFIG  a config under cesm1.2.1/configs/ that has a COMPONENTS file
#           (cam_aqua_fv, cam_land_fv, cam_mixed_fv)
#   DEST    the case's SourceMods directory, e.g. $CASEROOT/SourceMods
#
# Two layers, copied in this order:
#   1. cesm1.2.1/SourceMods/src.<comp>/       shared by every FV config
#   2. cesm1.2.1/configs/CONFIG/SourceMods/   the config's own files
# Only the components listed in configs/CONFIG/COMPONENTS are copied, so a
# case receives exactly the files it would have had from the per-config
# layout. A file present in both layers is an error, not an override: each
# file has exactly one home.
#
# Then the config's values (configs/CONFIG/exoplanet_values, "name = value"
# per line) are written into DEST/src.share/exoplanet_mod.F90. exoplanet_mod
# is one shared file; a config differs from it only in these values. Every
# name must be a parameter declared exactly once, with a single-token value
# (not a derived expression); all are checked before anything is copied.
#
# Existing files in DEST are overwritten; nothing is deleted.

set -eu

if [ $# -ne 2 ]; then
  echo "usage: $0 CONFIG DEST" >&2
  exit 2
fi
config=$1
dest=$2

root=$(cd "$(dirname "$0")" && pwd)
shared=$root/SourceMods
cfgdir=$root/configs/$config
complist=$cfgdir/COMPONENTS

if [ ! -f "$complist" ]; then
  echo "ERROR: $complist not found; '$config' is not a shared-tree config." >&2
  exit 1
fi
if [ ! -d "$dest" ]; then
  echo "ERROR: destination $dest does not exist (expected \$CASEROOT/SourceMods)." >&2
  exit 1
fi

comps=$(grep -v '^[[:space:]]*#' "$complist" | tr -s ' \t\n' ' ')

# Refuse a file that lives in both layers.
for comp in $comps; do
  [ -d "$cfgdir/SourceMods/src.$comp" ] || continue
  for f in "$cfgdir/SourceMods/src.$comp"/*; do
    [ -e "$f" ] || continue
    if [ -e "$shared/src.$comp/$(basename "$f")" ]; then
      echo "ERROR: src.$comp/$(basename "$f") is in both the shared tree and $config." >&2
      exit 1
    fi
  done
done

# A config overlay may not carry a component its COMPONENTS file omits.
if [ -d "$cfgdir/SourceMods" ]; then
  for d in "$cfgdir/SourceMods"/src.*; do
    [ -d "$d" ] || continue
    c=${d##*/src.}
    case " $comps " in
      *" $c "*) ;;
      *) echo "ERROR: $config has SourceMods/src.$c but COMPONENTS does not list '$c'." >&2; exit 1 ;;
    esac
  done
fi

# The config's exoplanet_mod.F90 values: parse and check them all first.
values=$cfgdir/exoplanet_values
exo_rel=src.share/exoplanet_mod.F90
exo_src=$shared/$exo_rel
[ -f "$cfgdir/SourceMods/$exo_rel" ] && exo_src=$cfgdir/SourceMods/$exo_rel
# A declaration of NAME whose value is one token, optionally followed by a comment.
decl() { printf '^[^!]*parameter[[:space:]]*::[[:space:]]*%s[[:space:]]*=' "$1"; }
assignments=
if [ -f "$values" ]; then
  case " $comps " in
    *" share "*) ;;
    *) echo "ERROR: $values exists but COMPONENTS does not list 'share'." >&2; exit 1 ;;
  esac
  [ -f "$exo_src" ] || { echo "ERROR: $exo_src not found." >&2; exit 1; }
  seen=" "
  assignments=$(sed -e 's/#.*//' -e '/^[[:space:]]*$/d' "$values")
  while IFS= read -r line; do
    [ -n "$line" ] || continue
    name=$(printf '%s' "${line%%=*}" | tr -d ' \t')
    value=$(printf '%s' "${line#*=}" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')
    case $line in *=*) ;; *) name= ;; esac
    if ! printf '%s' "$name" | grep -Eq '^[A-Za-z_][A-Za-z0-9_]*$' \
       || [ -z "$value" ] || printf '%s' "$value" | grep -q '[[:space:]|&\\!]'; then
      echo "ERROR: $values: cannot read '$line' (want: name = value, one token)." >&2
      exit 1
    fi
    case $seen in *" $name "*)
      echo "ERROR: $values sets $name twice." >&2; exit 1 ;;
    esac
    seen="$seen$name "
    ndecl=$(grep -cE "$(decl "$name")" "$exo_src" || true)
    if [ "$ndecl" -ne 1 ]; then
      echo "ERROR: $values sets $name, declared $ndecl times in $exo_src (need 1)." >&2
      exit 1
    fi
    if ! grep -Eq "$(decl "$name")[[:space:]]*[^[:space:]!]+[[:space:]]*(!.*)?\$" "$exo_src"; then
      echo "ERROR: $values sets $name, whose value in $exo_src is an expression, not a constant." >&2
      exit 1
    fi
  done <<EOF
$assignments
EOF
fi

n=0
for comp in $comps; do
  mkdir -p "$dest/src.$comp"
  for layer in "$shared/src.$comp" "$cfgdir/SourceMods/src.$comp"; do
    [ -d "$layer" ] || continue
    for f in "$layer"/*; do
      [ -f "$f" ] || continue
      cp -p "$f" "$dest/src.$comp/"
      n=$((n + 1))
    done
  done
done

# Write the values into the case's copy, replacing only the value token, so
# spacing and trailing comments stay as in the shared file.
nv=0
if [ -n "$assignments" ]; then
  exo=$dest/$exo_rel
  while IFS= read -r line; do
    [ -n "$line" ] || continue
    name=$(printf '%s' "${line%%=*}" | tr -d ' \t')
    value=$(printf '%s' "${line#*=}" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')
    sed -E "s|($(decl "$name")[[:space:]]*)[^[:space:]!]+|\\1$value|" "$exo" > "$exo.tmp"
    mv "$exo.tmp" "$exo"
    nv=$((nv + 1))
  done <<EOF
$assignments
EOF
fi
echo "install_sourcemods: $config -> $dest ($n files; $nv exoplanet_mod values; components: $comps)"
