#!/usr/bin/env bash
# Build the non-conda tools into ./bin (no root needed):
#   hickit + hickit.js (lh3/hickit), minibwa (lh3/minibwa), dipcall (lh3/dipcall)
# (dip-c itself comes from pip: run-dipc, installed by environment.yml)
# Usage:  bash install_tools.sh            # then:  export PATH=$PWD/bin:$PATH
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
SRC=$ROOT/tools_src; BIN=$ROOT/bin
mkdir -p "$SRC" "$BIN"
cd "$SRC"

# hickit: contact extraction, haplotype imputation, 3D modelling
[ -d hickit ] || git clone --depth 1 https://github.com/lh3/hickit.git
( cd hickit && make -j4 )
ln -sf "$SRC/hickit/hickit" "$BIN/hickit"
ln -sf "$SRC/hickit/hickit.js" "$BIN/hickit.js"

# minibwa: Hi-C / bisulfite-Hi-C aware mapper used by Dark-GT
[ -d minibwa ] || git clone --depth 1 https://github.com/lh3/minibwa.git
( cd minibwa && make -j4 )
ln -sf "$SRC/minibwa/minibwa" "$BIN/minibwa"

# dipcall: assembly-based diploid variant calling (prebuilt release kit)
if [ ! -d dipcall.kit ]; then
  curl -L -o dipcall.tar.bz2 https://github.com/lh3/dipcall/releases/download/v0.3/dipcall-0.3_x64-linux.tar.bz2
  tar -jxf dipcall.tar.bz2 && rm dipcall.tar.bz2
fi
# run-dipcall locates its bundled helpers next to itself, so use a wrapper rather than a symlink
printf '#!/bin/sh\nexec "%s/dipcall.kit/run-dipcall" "$@"\n' "$SRC" > "$BIN/run-dipcall"
chmod +x "$BIN/run-dipcall"

echo "Tools installed in $BIN. Add to PATH:  export PATH=$BIN:\$PATH"
