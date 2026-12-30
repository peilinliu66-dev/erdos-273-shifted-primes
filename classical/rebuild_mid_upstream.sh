#!/usr/bin/env bash
# Rebuild the middle tail from source in a fresh working directory.
# Usage: bash classical/rebuild_mid_upstream.sh OUTPUT [cpu|gpu|both] [CUTFILE]
# A supplied CUTFILE is an optional LP proposal. It is verified by integer
# arithmetic when forming mh23orig.txt. No original price is reused.
set -euo pipefail
if (( $# < 1 || $# > 3 )); then
    printf '%s\n' 'Usage: rebuild_mid_upstream.sh OUTPUT [cpu|gpu|both] [CUTFILE]' >&2
    exit 2
fi
source_root=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
out=$1
mode=${2:-both}
case $mode in cpu|gpu|both) ;; *) exit 2 ;; esac
witness=${3:-}
py=${MID_PYTHON:-python3}
cxx=${CXX:-g++}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset JSP_TMP_OUT MID_EXTRA MID_BREAK PYTHONOPTIMIZE
if [[ -e $out ]]; then
    printf '%s\n' 'OUTPUT must be a new directory.' >&2
    exit 2
fi
mkdir -- "$out"
mkdir -- "$out/classical"
cp -- "$source_root/screen273.hpp" "$out/"
cp -- "$source_root/classical"/{mid.params,mid_base.cpp} "$out/classical/"
if [[ $mode != gpu ]]; then
    helpers=(
        near_roots.py near_prepare.py near_fft.hpp near_bound.cpp near_price.py
        near_cells.py near_combine.py mid_pulse.hpp mid_simd.hpp mid_data.py
        mid_pulse_base.cpp mid_direct.cpp mid_coupon.cpp mid_coupon_powers.cpp
        far_coupon.cpp mid_errors.py mid_cells.py mid_price.py tail273.py
        mid_dual_hist.cpp mid_dual_pick.cpp dual_step.hpp mid_dual_price.py
        extra_bound.cpp extra_data.py extra_hist.hpp extra_errors.py extra_proj.py
        hybrid_bound.cpp hybrid_mid.py hybrid_price.py cut_bound.py cut_geometry.py
        cut_generate.py cut_lp.py integral_lp.py expanded_tables.py lowx_extend.py
        pulse_residual_make.py mid_residual_price.py angular_low_make.py
        angular_low.cpp angular_price.py phase_price.py tail_masks.py more_masks.py
    )
    for f in "${helpers[@]}"; do
        cp -- "$source_root/classical/$f" "$out/classical/"
    done
    if [[ -n $witness ]]; then
        cp -- "$witness" "$out/classical/mh19cuts.txt"
    fi
fi
if [[ $mode != cpu ]]; then
    cp -- "$source_root"/{gpu273.cpp,gpu273.cu,compile273.py,outer273.py,moregpu273.py} "$out/"
    cp -- "$source_root/classical"/{gpu_fast.cpp,fast_end.hpp,far_commands.txt} "$out/classical/"
fi
cd -- "$out"
build() { "$cxx" -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math "$@"; }
python_utf8() { "$py" -B -X utf8 -u "$@"; }
if [[ $mode != gpu ]]; then
    cd classical
    python_utf8 near_roots.py
    python_utf8 mid_data.py --params mid.params --out mid.dat
    build mid_pulse_base.cpp -o mid_pulse_base
    ./mid_pulse_base mid.params 100000000000 mid11.bin
    build mid_direct.cpp -o mid_direct
    ./mid_direct mid.params 2 103 5002 1000 300000000 1000000 100000 11 997 1 midpowers.txt
    ./mid_direct mid.params 2 103 5002 300000000 100000000000 1000000 50000 11 997 1 midpowersB.txt
    build mid_coupon.cpp -o mid_coupon
    build mid_coupon_powers.cpp -o mid_coupon_powers
    ./mid_coupon mid.params 103 1009 100000000000 1000000000000 443 19200 1 mc11x.txt
    ./mid_coupon_powers mid.params mc11p.txt
    build far_coupon.cpp -o far_coupon
    ./far_coupon mid.params 103 151 10000000000000 100000000000000 997 19200 1 fc13A.txt 32
    ./far_coupon mid.params 152 241 10000000000000 100000000000000 997 19200 1 fc13B.txt 64
    ./far_coupon mid.params 242 359 10000000000000 40000000000000 997 19200 1 fc13C.txt 64

    export MID_PARAMS=mid.params MID_R=100000000000
    build -DLATE_PULSE near_bound.cpp -o mid_pulse
    build -DLATE_PULSE -DPULSE_SIMD -include immintrin.h near_bound.cpp -o mid_fast
    MID_META=mp11.meta ./mid_pulse mid mp11 1000000 10000000 67 1
    MID_META=mpf11.meta ./mid_fast mid mpf11 1000000 10000000 97 1 105 mp11.bin
    python_utf8 extra_data.py --meta mpf11.meta --output extra13.dat --cutoff 10000000000000
    export EXTRA_DATA=extra13.dat
    build -fopenmp extra_bound.cpp -o extra_bound
    ./extra_bound mid.dat mpf11.bin mex13 127 1
    ./extra_bound mid.dat mex13.bin mex151 151 1
    build mid_dual_hist.cpp -o mid_dual_hist
    build -DEXTRA_MARKS mid_dual_hist.cpp -o extra_dual_hist
    build -DSTRONGER mid_dual_pick.cpp -o mid_integral_pick
    MID_META=mpdu.meta ./mid_dual_hist mid.dat mdh11.bin 97
    ./mid_integral_pick mpf11.bin mdh11.bin mdp11I.bin
    ./extra_dual_hist mid.dat medh151.bin 151 mdh11.bin
    ./mid_integral_pick mex151.bin medh151.bin medp151I.bin

    build -DHYBRID_PULSE -fopenmp hybrid_bound.cpp -o hybrid_pulse
    build -DHYBRID_EXTRA -fopenmp hybrid_bound.cpp -o hybrid_extra
    mark() {
        local p=$1
        MID_META=mh"$p"H.meta ./mid_dual_hist mid.dat mh"$p"H0.bin 97 "$p"
        ./extra_dual_hist mid.dat mh"$p"H.bin 151 mh"$p"H0.bin
        python_utf8 hybrid_mid.py "$p" --probe
        ./mid_integral_pick mh"$p"proposal.bin mh"$p"H.bin mh"$p"I.bin
    }
    for p in 13 17 19 23; do
        MID_META=mh"$p".meta ./hybrid_pulse mid.dat mh"$p".bin 1000000 151 "$p" 1
        ./hybrid_extra mid.dat me"$p".bin 1000000 151 "$p" 1
        if [[ $p == 19 && ! -s mh19cuts.txt ]]; then
            mark 19
            python_utf8 cut_generate.py mh19 1985 mh19cuts.txt
        fi
    done
    mark 23
    python_utf8 expanded_tables.py save mh23 mh19

    MID_META=exm61.meta ./mid_fast mid exm61 30000000 1000000000 61 1 105
    python_utf8 pulse_residual_make.py
    build mid_residual.cpp -o mid_residual
    MID_META=mr53.meta MID_SQ_META=mr53sq.meta ./mid_residual mid mr53 1000000 10000000 53
    python_utf8 angular_low_make.py
    build -DANGULAR_MID angular_low.cpp -o angular_mid
    MID_META=angular.meta ./angular_mid mid_first.txt
    cd ..
fi
if [[ $mode != cpu ]]; then
    python_utf8 compile273.py 2048 4
    python_utf8 compile273.py 1024 4
    cuda=()
    if [[ -d /usr/lib/wsl/lib ]]; then cuda+=(-L/usr/lib/wsl/lib); fi
    build -DNX=2048 gpu273.cpp "${cuda[@]}" -lcuda -o gpu273x
    build -DNX=1024 gpu273.cpp "${cuda[@]}" -lcuda -o gpu273
    build -DNX=1024 classical/gpu_fast.cpp "${cuda[@]}" -lcuda -o classical/gpu_taufast
    ./gpu273x 1013 5002 100000000000 1000000000000 2048 997 0 0 gpuA273.txt
    ./gpu273 103 5002 1000000000000 10000000000000 1024 997 0 0 gpuB273.txt
    python_utf8 outer273.py
    python_utf8 moregpu273.py
fi
printf 'Completed the %s upstream calculations in %s\n' "$mode" "$PWD"
