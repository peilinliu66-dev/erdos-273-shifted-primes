#!/usr/bin/env bash
# Run from graphs/ on Linux. This builds verifiers only, never the arithmetic tables.
set -euo pipefail
test -f ./frontproof.cpp
test -f ../staticbank273.cpp
D="${E273_TMP:-../store}"
mkdir -p -- "$D"
D="$(cd -- "$D" && pwd -P)"
frontcheck=(g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512 -ffp-contract=off)
bankcheck=(g++ -O3 -std=c++17 -march=native -mprefer-vector-width=512)
build273() {
    local dst="$1"
    shift
    "$@" -o "$dst.building"
    mv -- "$dst.building" "$dst"
}
build273 ./front303 "${frontcheck[@]}" frontproof.cpp
build273 ./frontdeep "${frontcheck[@]}" -DFULL_DEPTH frontproof.cpp
for p in pool mix fast vol fold tri pari rate net cap union pass flag; do
    build273 "$D/$p"check273 "${frontcheck[@]}" "$p"check273.cpp
done
cd ..
build273 "$D/flat273" "${bankcheck[@]}" flatbank273.cpp
build273 "$D/static273" "${bankcheck[@]}" staticbank273.cpp
build273 "$D/band273" "${bankcheck[@]}" band273.cpp
build273 "$D/plus273" "${bankcheck[@]}" -DEXTRA_BAND band273.cpp
build273 "$D/fused273" "${bankcheck[@]}" fused273.cpp
build273 "$D/qshift273" "${bankcheck[@]}" -DSHIFTQ_TABLE fused273.cpp


build273 highgain/ranktag.so gcc -O3 -std=c11 -fPIC -shared highgain/ranktag.c
