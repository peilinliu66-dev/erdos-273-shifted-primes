#!/usr/bin/env bash
# Recompute only the classical tail tables of Erdős 273 from this directory.
# Arguments: (both|high|middle|high-hybrid|middle-hybrid), last high prime,
# last middle prime. For the *-hybrid modes the corresponding base tables must exist.
set -eu -o pipefail
cd -- "$(dirname -- "$0")"
mode=${1:-both}
case "$mode" in both|high|middle|high-hybrid|middle-hybrid) ;; *) exit 2 ;; esac
endhigh=${2:-29}
endmid=${3:-19}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmpdir="${JSP_TMP_OUT:-.}"
[[ -d "$tmpdir" ]] || { echo "missing JSP_TMP_OUT directory" >&2; exit 2; }
build() {
    g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math "$@"
}
seqprimes() {
    python3 -c 'import sys
from near_prepare import primes
p=int(sys.argv[1])
assert p in primes(97)
print(*primes(p))' "$1"
}
hprimes=$(seqprimes "$endhigh")
mprimes=$(seqprimes "$endmid")
if [[ "$mode" == both || "$mode" == high || "$mode" == middle ]]; then
    python3 near_roots.py
fi
build -DSTRONGER mid_dual_pick.cpp -o mid_integral_pick
if [[ "$mode" == both || "$mode" == high ]]; then
    build -fopenmp near_bound.cpp -o near_bound
    build near_spatial.cpp -o near_spatial
    build prime_prefix.cpp -o prime_prefix
    ./prime_prefix 39 > prime39.txt
    python3 high32.py --threads 2
    build -DHIGH_MARKS mid_dual_hist.cpp -o high_dual_hist
    ./high_dual_hist high32.dat high32H.bin 127 10000000
    ./mid_integral_pick high32_run.bin high32H.bin high32I.bin
    ./high_dual_hist high32far.dat high32farH.bin 47 1000000
    ./mid_integral_pick high32far_run.bin high32farH.bin high32farI.bin
    python3 high_dual.py
fi
if [[ "$mode" == both || "$mode" == high || "$mode" == high-hybrid ]]; then
    build -fopenmp hybrid_bound.cpp -o hybrid_bound
    build -DHIGH_MARKS mid_dual_hist.cpp -o hybrid_hist
    for p in $hprimes; do
        ./hybrid_bound high32.dat "$tmpdir"/hx"$p".bin 10000000 127 "$p" 1
    done
    h=hx"$endhigh"
    ./hybrid_hist high32.dat "$tmpdir"/"$h"H.bin 127 10000000 "$endhigh"
    python3 hybrid_price.py "$endhigh" --probe
    ./mid_integral_pick "$tmpdir"/"$h"proposal.bin "$tmpdir"/"$h"H.bin "$tmpdir"/"$h"I.bin
    python3 hybrid_price.py "$endhigh"
    if [[ "$mode" != high-hybrid ]]; then
        build -DHIGH_WIDE high_coupon.cpp -o high_wide
        ./high_wide high32.params 5003 20000 5002 1000000000 997 1108800 1 hcw9.txt
        ./high_wide high32.params 5003 10000 1000000000 4000000000 997 1108800 1 hcw4b.txt
        python3 high_discount.py "$h"cells.txt "$h"widecells.txt hcw9.txt hcw4b.txt
    fi
fi
if [[ "$mode" == both || "$mode" == middle ]]; then
    python3 mid_data.py --params mid.params --out mid.dat
    build mid_pulse_base.cpp -o mid_pulse_base
    build mid_direct.cpp -o mid_direct
    build -DLATE_PULSE near_bound.cpp -o mid_pulse
    build -DLATE_PULSE -DPULSE_SIMD -include immintrin.h near_bound.cpp -o mid_fast
    ./mid_pulse_base mid.params 100000000000 mid11.bin
    ./mid_direct mid.params 2 103 5002 1000 300000000 1000000 100000 11 997 1 midpowers.txt
    ./mid_direct mid.params 2 103 5002 300000000 100000000000 1000000 50000 11 997 1 midpowersB.txt
    MID_PARAMS=mid.params MID_R=100000000000 MID_META=mp11.meta ./mid_pulse mid mp11 1000000 10000000 67 1
    MID_PARAMS=mid.params MID_R=100000000000 MID_META=mpf11.meta ./mid_fast mid mpf11 1000000 10000000 97 1 105 mp11.bin
    build mid_coupon.cpp -o mid_coupon
    ./mid_coupon mid.params 103 1009 100000000000 1000000000000 443 19200 1 mc11x.txt
    build mid_coupon_powers.cpp -o mid_coupon_powers
    ./mid_coupon_powers mid.params mc11p.txt
    build mid_dual_hist.cpp -o mid_dual_hist
    MID_PARAMS=mid.params MID_R=100000000000 MID_META=mpdu.meta ./mid_dual_hist mid.dat mdh11.bin 97
    ./mid_integral_pick mpf11.bin mdh11.bin mdp11I.bin
    python3 extra_data.py --meta mpf11.meta --output extra13.dat --cutoff 10000000000000
    build -fopenmp extra_bound.cpp -o extra_bound
    build -DEXTRA_MARKS mid_dual_hist.cpp -o extra_dual_hist
    EXTRA_DATA=extra13.dat ./extra_bound mid.dat mpf11.bin mex13 127 2
    EXTRA_DATA=extra13.dat ./extra_bound mid.dat mex13.bin mex151 151 2
    EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat medh151.bin 151 mdh11.bin
    ./mid_integral_pick mex151.bin medh151.bin medp151I.bin
    build far_coupon.cpp -o far_coupon
    ./far_coupon mid.params 103 151 10000000000000 100000000000000 997 19200 1 fc13A.txt 32
    ./far_coupon mid.params 152 241 10000000000000 100000000000000 997 19200 1 fc13B.txt 64
    ./far_coupon mid.params 242 359 10000000000000 40000000000000 997 19200 1 fc13C.txt 64
fi
if [[ "$mode" == both || "$mode" == middle || "$mode" == middle-hybrid ]]; then
    build -DHYBRID_PULSE -fopenmp hybrid_bound.cpp -o hybrid_pulse
    build -DHYBRID_EXTRA -fopenmp hybrid_bound.cpp -o hybrid_extra
    build mid_dual_hist.cpp -o hybrid_mid_hist
    if [[ "$mode" == middle-hybrid ]]; then build -DEXTRA_MARKS mid_dual_hist.cpp -o extra_dual_hist; fi
    for p in $mprimes; do
        MID_PARAMS=mid.params MID_R=100000000000 MID_META=mh"$p".meta ./hybrid_pulse mid.dat "$tmpdir"/mh"$p".bin 1000000 151 "$p" 1
        EXTRA_DATA=extra13.dat ./hybrid_extra mid.dat "$tmpdir"/me"$p".bin 1000000 151 "$p" 1
    done
    h=mh"$endmid"
    MID_PARAMS=mid.params MID_R=100000000000 MID_META="$h"H.meta ./hybrid_mid_hist mid.dat "$tmpdir"/"$h"H0.bin 97 "$endmid"
    EXTRA_DATA=extra13.dat ./extra_dual_hist mid.dat "$tmpdir"/"$h"H.bin 151 "$tmpdir"/"$h"H0.bin
    python3 hybrid_mid.py "$endmid" --probe
    ./mid_integral_pick "$tmpdir"/"$h"proposal.bin "$tmpdir"/"$h"H.bin "$tmpdir"/"$h"I.bin
    python3 hybrid_mid.py "$endmid"
fi
