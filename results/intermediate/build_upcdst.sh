#!/bin/bash
# Run from results/intermediate/ (or from anywhere):   ./build_upcdst.sh
#
# Builds the reader library of the MC files, lib/libUPCDst.so: the data classes of the UPCDst
# (StUPCEvent, StUPCTrack, ...) and their ROOT dictionary. Local ROOT only, no STAR environment.
#
# Reads    ../../mc/upcdst/StRoot/StUPCFilterMaker/   class sources (*.h, *.cxx)
#          ../../mc/upcdst/include/star-upcLinkDef.h  list of the classes for the dictionary
# Writes   lib/libUPCDst.so, lib/libUPCDst_rdict.pcm, lib/libUPCDst.rootmap, lib/G__UPCDst.cxx
#
# The library is loaded by step01_mc_minitree.C (upcDstLibrary in inputs.h).
set -e

# Folders: this script, the class sources, the output.
HERE=$(cd "$(dirname "$0")" && pwd)
UPCDST=$HERE/../../mc/upcdst
SRC=$UPCDST/StRoot/StUPCFilterMaker
OUT=$HERE/lib
mkdir -p "$OUT" && cd "$OUT"

# Data classes that go into the library (the maker and its utilities need the STAR libraries).
CLASSES="StUPCEvent StUPCTrack StUPCBemcCluster StUPCVertex StUPCMCTrack StUPCMCEvent StUPCMCVertex
         StRPEvent StUPCRpsTrack StUPCRpsTrackPoint StUPCRpsCluster StUPCTofHit"
HDRS=""; SRCS=""
for c in $CLASSES; do HDRS="$HDRS $c.h"; SRCS="$SRCS $SRC/$c.cxx"; done

# Dictionary.
rootcling -f G__UPCDst.cxx -s libUPCDst.so -rml libUPCDst.so -rmf libUPCDst.rootmap \
  -I"$SRC" $HDRS "$UPCDST/include/star-upcLinkDef.h"

# Shared library: dictionary + class sources.
c++ -shared -fPIC -O2 $(root-config --cflags) -I"$SRC" G__UPCDst.cxx $SRCS \
  $(root-config --libs) -lEG -o libUPCDst.so
echo "built $OUT/libUPCDst.so"
