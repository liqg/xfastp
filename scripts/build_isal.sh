#!/usr/bin/env bash
# Build ISA-L from rapidgzip's embedded submodule into build/isal.
#
# Tries autotools first. If libtool/autotools are unusable (this happens when
# the only libtoolize on PATH was built for a prefix that no longer exists),
# fall back to ISA-L's own Makefile.unx, which needs only nasm and a C
# compiler and produces the same optimized static library (asm included,
# -O2 -DNDEBUG for library targets).
set -uo pipefail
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

export PATH="$NASM_PREFIX/bin:$PATH"

build_autotools() {
  # Fix generated aux symlinks that point to an old absolute path.
  if [ -e "$ISAL/build-aux/ltmain.sh" ] && [ ! -f "$ISAL/build-aux/ltmain.sh" ]; then
    LT=$(command -v libtoolize || true)
    [ -z "$LT" ] && LT="$LIBTOOL_PREFIX/bin/libtoolize"
    [ -f "$LT" ] || return 1
    rm -f "$ISAL/build-aux/ltmain.sh"
    cp "$(dirname "$LT")/../share/libtool/build-aux/ltmain.sh" "$ISAL/build-aux/ltmain.sh" || return 1
  fi
  if [ ! -f "$ISAL/configure" ]; then
    (cd "$ISAL" && ./autogen.sh >/dev/null 2>&1) || return 1
  fi
  (cd "$ISAL" && ./configure --prefix="$PREFIX" >/dev/null 2>&1) || return 1
  (cd "$ISAL" && make -j"$(nproc)" >/dev/null 2>&1) || return 1
  (cd "$ISAL" && make install >/dev/null 2>&1) || return 1
  [ -f "$OUT" ]
}

build_unx() {
  [ -f "$ISAL/Makefile.unx" ] || return 1
  (cd "$ISAL" && make -f Makefile.unx -j"$(nproc)" >/dev/null 2>&1) || return 1
  [ -f "$ISAL/bin/isa-l.a" ] || return 1
  mkdir -p "$PREFIX/lib" "$PREFIX/include"
  cp "$ISAL/bin/isa-l.a" "$OUT" || return 1
  cp -r "$ISAL/include/." "$PREFIX/include/" 2>/dev/null || true
  [ -f "$OUT" ]
}

if build_autotools; then
  echo "Built ISA-L with autotools: $OUT"
elif build_unx; then
  echo "Built ISA-L with Makefile.unx: $OUT"
else
  echo "ISA-L build failed (autotools and Makefile.unx)" >&2
  exit 1
fi
