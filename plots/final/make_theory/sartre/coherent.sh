#!/bin/bash
# Apply the coherent FFT normalization and the RHIC XnXn selection to a
# private copy of Sartre 2.20.1. Always start from the pristine kernel.
set -euo pipefail
cd "$(dirname "$0")"/build
export SARTRE_DIR=$PWD/local/sartre
src=upstream/src/CrossSection.cpp
patch -s -F 0 -o CrossSectionNormalized.cpp "$src" < ../coherent_normalization.diff
src=CrossSectionNormalized.cpp
if [[ ${1:-} == check ]]; then
    # Test the normalization before substituting the experimental neutron tag.
    c++ -O3 -DNDEBUG -std=c++17 -I"$SARTRE_DIR/include" -I/opt/homebrew/include -I"$(root-config --incdir)" -c ../check_normalization.cpp "$src"
    (cd ex && sed 's@CMakeFiles/tableGeneratorUPCMain.dir/tableGeneratorUPCMain.cpp.o -o tableGeneratorUPCMain@../check_normalization.o ../CrossSectionNormalized.o -o ../check_normalization@' CMakeFiles/tableGeneratorUPCMain.dir/link.txt | bash)
    ./check_normalization
    exit
fi
grep -Fq 'if (Bx * Bx + By * By < B0 * B0) continue;' "$src"
grep -Fq 'total_integral += weight * total_mag2;' "$src"
sed -e 's/if (Bx \* Bx + By \* By < B0 \* B0) continue;/extern double mutualExcitation(size_t, double, double, double);/' \
    -e 's/total_integral += weight \* total_mag2;/total_integral += weight * total_mag2 * mutualExcitation(idx, Bx, By, hbarc);/' \
    "$src" > CrossSectionXnXn.cpp
grep -Fq 'total_mag2 * mutualExcitation(' CrossSectionXnXn.cpp
c++ -O3 -DNDEBUG -std=c++17 -I"$SARTRE_DIR/include" -I/opt/homebrew/include -I"$(root-config --incdir)" -c ../coherent.cpp CrossSectionXnXn.cpp
(cd ex && sed 's@CMakeFiles/tableGeneratorUPCMain.dir/tableGeneratorUPCMain.cpp.o -o tableGeneratorUPCMain@../coherent.o ../CrossSectionXnXn.o -o ../coherent@' CMakeFiles/tableGeneratorUPCMain.dir/link.txt | bash)
if [[ ${1:-} == build ]]; then exit 0; fi
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p coherent_logs
for ((i=0; i<360; i+=18)); do echo "$i"; done |
    xargs -P "${JOBS:-6}" -n 1 bash -c './coherent "$0" "$(($0+18))" 20 > "coherent_logs/$0.log"'
awk '$1=="coherent" && NF==3 {print $2,$3}' coherent_logs/*.log | sort -n > coherent.txt
echo '# pT^2 low high, coherent XnXn (FFT cell area included, full amplitude /16pi convention), incoherent XnXn, incoherent 1/2 (0nXn + Xn0n) [mb/(GeV/c)^2]' > sartre_spectrum.txt
paste coherent.txt hot_full.txt | awk '{
    if (NF!=6 || $1!=NR-1 || $2<0 || $5<0 || $6<$5 || ($3>=0.0001 && ($5==0 || $2==0))) exit 1
    printf "%s %s %s %s %.10g\n",$3,$4,$2,$5,$6-$5
} END {if(NR!=360) exit 1}' >> sartre_spectrum.txt
mv sartre_spectrum.txt ../../
