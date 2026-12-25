#!/bin/sh
# Rerun the 3-D cases of the paper from the mesh on. Results go to rerun/ and do not overwrite results_3d/.
#   sh rerun.sh                 all four cases, one after the other
#   sh rerun.sh sau_Z 10        one plate (sau_Z or phang_U) at one inlet temperature (10 or 29 C)
# Needs OpenFOAM v2512 (source its etc/bashrc first), numpy and scipy.
set -e
cd "$(dirname "$0")"
python3 -c "import numpy, scipy" || { echo "numpy and scipy are missing: pip install -r requirements.txt"; exit 1; }
command -v blockMesh > /dev/null || { echo "OpenFOAM is not loaded"; exit 1; }
if [ $# -eq 0 ]; then
    for T in 10 29; do for g in sau_Z phang_U; do sh ./rerun.sh $g $T; done; done
    exit 0
fi
g=$1; T=$2
case $g in sau_Z) geo="12 4 Z";; phang_U) geo="12 1 U";; *) echo "unknown plate: $g"; exit 1;; esac
case $T in 10) K=283.15;; 29) K=302.15;; *) echo "unknown temperature: $T"; exit 1;; esac
export NUOC=$T
c=rerun/${g}_$T
mkdir -p rerun; rm -rf "$c"
echo "== $g, $T C: mesh and flow (log: $c/log.mesh, $c/log.flow)"
python3 make_tam.py "$c" $geo 0.5 $K
sh ./Allrun_tam "$c"
python3 luu_luong.py "$c"
for k in tat lt; do
    echo "== $g, $T C, $k: transient temperature"
    python3 giai_lien.py "$c" ../results_3d/${g}_${T}_$k.json rerun/r_${g}_${T}_$k.json
    if [ $g = sau_Z ]; then
        echo "== $g, $T C, $k: with edge and tab heat loss"
        python3 giai_mep.py "$c" ../results_3d/mep_${g}_${T}_$k.json rerun/r_mep_${g}_${T}_$k.json
    fi
done
