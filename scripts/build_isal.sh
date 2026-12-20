#!/usr/bin/env bash
# Build ISA-L 2.32.1 from rapidgzip's embedded submodule into build/isal.
# Needs nasm >= 2.14 and autotools. Set NASM_PREFIX / LIBTOOL_PREFIX if they
# are not on PATH.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
LIBTOOL_PREFIX=${LIBTOOL_PREFIX:-$ROOT/deps/prefix}
NASM_PREFIX=${NASM_PREFIX:-$ROOT/deps/prefix}
ISAL="$ROOT/deps/rapidgzip/librapidarchive/src/external/isa-l"
PREFIX="$ROOT/build/isal"
OUT="$PREFIX/lib/libisal.a"

if [ -f "$OUT" ]; then
  echo "ISA-L already built: $OUT"
  exit 0
fi

# Fix generated aux symlinks that point to an old absolute path.
if [ -e "$ISAL/build-aux/ltmain.sh" ] && [ ! -f "$ISAL/build-aux/ltmain.sh" ]; then
  LT=$(command -v libtoolize || true)
  if [ -z "$LT" ] && [ -n "$LIBTOOL_PREFIX" ]; then
    LT="$LIBTOOL_PREFIX/bin/libtoolize"
  fi
  if [ -z "$LT" ] || [ ! -f "$LT" ]; then
    echo "libtoolize not found; set LIBTOOL_PREFIX" >&2; exit 1
  fi
  rm -f "$ISAL/build-aux/ltmain.sh"
  cp "$(dirname "$LT")/../share/libtool/build-aux/ltmain.sh" "$ISAL/build-aux/ltmain.sh"
fi

if [ ! -f "$ISAL/configure" ]; then
  (cd "$ISAL" && ./autogen.sh >/dev/null 2>&1)
fi

export PATH="$NASM_PREFIX/bin:$PATH"
(cd "$ISAL" && ./configure --prefix="$PREFIX" >/dev/null 2>&1)
(cd "$ISAL" && make -j"$(nproc)" >/dev/null 2>&1)
(cd "$ISAL" && make install >/dev/null 2>&1)
echo "Built ISA-L: $OUT"
