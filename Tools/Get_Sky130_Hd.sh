#!/usr/bin/env bash
# Download the SKY130 HD standard cells (GDS of every cell, cell LEFs, tech LEF) for Gds_To_Def.py / Lef_To_Def.py.
# Only those files are fetched (about 8 MB), from github.com/google/skywater-pdk-libs-sky130_fd_sc_hd.
#
#   bash Get_Sky130_Hd.sh                # into SAM_PEX/Libraries/Sky130_Fd_Sc_Hd
#   bash Get_Sky130_Hd.sh DIR            # into DIR
#
# Afterwards:
#   DIR/cells/<type>/sky130_fd_sc_hd__<type>_<n>.gds   one GDS per cell   (Gds_To_Def.py --cells DIR/cells)
#   DIR/Cells.lef                                       every cell's LEF, in one file   (Lef_To_Def.py)
#   DIR/tech/sky130_fd_sc_hd.tlef                       tech LEF: wire widths and vias  (--tech-lef)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DIR="${1:-$(dirname "$HERE")/Libraries/Sky130_Fd_Sc_Hd}"
URL=https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd.git

if [ -d "$DIR/.git" ]; then
  echo "already there: $DIR (delete it to fetch again)"
else
  mkdir -p "$(dirname "$DIR")"
  git clone -q --depth 1 --filter=blob:none --no-checkout "$URL" "$DIR"
  cd "$DIR"
  git sparse-checkout init --no-cone
  printf '/cells/*/*.gds\n/cells/*/sky130_fd_sc_hd__*[0-9].lef\n/tech/*.tlef\n' > .git/info/sparse-checkout
  git checkout -q
fi
cd "$DIR"
cat cells/*/sky130_fd_sc_hd__*[0-9].lef > Cells.lef
echo "$(find cells -name '*.gds' | wc -l) cell GDS, $(grep -c '^MACRO' Cells.lef) cells in Cells.lef, tech LEF: $DIR/tech/sky130_fd_sc_hd.tlef"