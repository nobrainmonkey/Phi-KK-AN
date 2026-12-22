#!/bin/bash
# Runs Sartre for figure 3(b) and writes ../sartre.txt. About 12 minutes with 10 processes: JOBS=10 ./run.sh
# Needs ROOT, GSL, Boost, cmake and git. Everything is built and written in build/.
# Delete build/ first if sartre.diff, au.card, proton.card or block.cpp changed: finished parts are not redone.
set -euo pipefail
cd "$(dirname "$0")"; here=$PWD; jobs=${JOBS:-8}; mkdir -p build; cd build

# ---- Sartre 2.20.1 with sartre.diff: strange-quark mass 0.314 GeV and the phi wave function for it (wave.C).
#      The other lines of the patch are technical: the t grid also for UPC, a fixed random seed, two double frees
if [ ! -d upstream ]; then
    git clone "${SARTRE:-https://github.com/tobiastoll/sartre.git}" upstream
    git -C upstream checkout --detach a3044707c73664950e71b9138c211824f9d562d9
    git -C upstream apply "$here/sartre.diff"
fi
cmake -S upstream -B obj -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$PWD/local" -DENABLE_INCLUSIVE_DIFFRACTION=OFF
cmake --build obj -j "$jobs"; cmake --install obj
export SARTRE_DIR=$PWD/local/sartre
cmake -S "$SARTRE_DIR/examples" -B ex -DCMAKE_BUILD_TYPE=Release -DENABLE_INCLUSIVE_DIFFRACTION=OFF
cmake --build ex --target tableGeneratorUPCMain
for f in block spectrum; do   # linked like Sartre's own table generator
    c++ -O3 -DNDEBUG -std=c++17 -I"$SARTRE_DIR/include" -I/opt/homebrew/include -I"$(root-config --incdir)" -c "$here/$f.cpp" -o $f.o
    (cd ex && sed "s@CMakeFiles/tableGeneratorUPCMain.dir/tableGeneratorUPCMain.cpp.o -o tableGeneratorUPCMain@../$f.o -o ../$f@" CMakeFiles/tableGeneratorUPCMain.dir/link.txt | bash)
done

# ---- proton tables, and 10 x 1000 gold nuclei with fluctuating (hot) and with smooth nucleons
{ echo "proton 0"; for n in 0 1 2 3 4 5 6 7 8 9; do echo "hot $n"; echo "smooth $n"; done; } | xargs -n 2 -P "$jobs" "$here/job.sh"

# ---- cross sections times the photon flux
for k in smooth hot; do ./spectrum $k 10 "$here/upc.card" "$here/photon_flux.txt"; done
{ echo "# Sartre 2.20.1, incoherent phi in Au+Au at 200 GeV, |y| < 0.5. bSat dipole model, strange-quark mass 0.314 GeV (arXiv:2612.29013). Not scaled to the data. Made by sartre/run.sh"
  echo "# pT^2 low, high   smooth nucleons: XnXn, XnXn + 1/2 (0nXn + Xn0n)   fluctuating nucleons: the same   [mb/(GeV/c)^2]"
  paste -d ' ' smooth.txt hot.txt | awk '{ print $1, $2, "", $3, $4, "", $7, $8 }'; } > "$here/../sartre.txt"
