# Replaying the finite checks on Linux

The vectorized pricing code requires an x86-64 CPU with AVX-512F and DQ. Upstream sieves may also require IFMA. Use Linux, Bash, gzip, GCC and G++ with C++17 support, and Python 3.10 or later with NumPy, SymPy and Numba. Use a writable directory with a case-sensitive filesystem. Keep Python and C++ assertions enabled. Run these commands from the exported root.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy sympy numba
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
unset PYTHONOPTIMIZE LATE_MODEL LOW_MODEL SYMMETRY CAPRULE STARTQ
export E273_TMP="$PWD/store"
cd graphs
python -X utf8 replay273.py --plan --stop 3
python -X utf8 replay273.py --run --section origin
```

The last command compiles the root enumerator, enumerates the 303 cases, and checks their uncovered positions. It requires only the source distribution. To test one rational dual independently, run this from `graphs/`.

```bash
(cd .. && python -X utf8 select273.py replay <(head -n 1 "$E273_TMP/mixrt.skip"))
```

The rational head checks use `curall273.txt` for the 96 cells and `graphs/exacttransfer4.out` for the matching. To regenerate the latter separately, run from `graphs/`. This writes to a new directory and preserves the distribution's copy.

```bash
work=$(mktemp -d)
cp exacttransfer.cpp rank4.in "$work/"
(
    cd "$work" || exit 1
    g++ -O3 -std=c++17 exacttransfer.cpp -o exacttransfer
    ./exacttransfer 1500000 25 16 5000 < rank4.in > exacttransfer4.out
)
echo "$work/exacttransfer4.out"
```

## Additional inputs for the full replay

Place the additional data in the following directories. Each path is relative to the exported root. If moving `store/`, move the entire directory including its small tables, and set `E273_TMP` to the new absolute path before compiling or running. The other directories stay in the source tree.

| Directory | Required inputs |
| --- | --- |
| `graphs/` | Direct and pinned JSON documents, plus the two `.pin` files. |
| `store/` | Pin hints, plus the dense archive containing `front33.moves.gz` and 510 pairs of `.cert.gz` and `.open` files. The source distribution already contains `mixrt.skip` and its filtered list `mixrt.3.open`. |
| `store/rigid/` | The six-address `.verified` indexes, the documents and joint records they use, and all referenced static anchors. |
| `store/` | For every prime q from 13 through 101, the five `.tiny` files with prefixes `grid12`, `grid96`, `shiftS`, `shiftM`, `shiftG`, plus `extB{q}.aux`, `extQ{q}.aux`, `sizeB{q}.lin`. Each prefix is followed by q and the extension. The same archive `early.zip` provides `credit273.tbl`, `credit273.fee`, `slope273.tbl`, `bridge273.tbl` and `bridge273.fee` for the batch checks. |
| `highgain/` | `tag103-251.txt`, `tag257-509.txt`, `tag509.npz`, `tag509ext.npz`, `tag509rank.npz`, `rank600_103-251.npz`, `rank420_257-701.npz`, `rankcap103_251.npz`, `rankcap257_701.npz`, `rankadd709_1201.npz`. |

### Restoring the data

Download all the assets of the [numerical release](https://github.com/peilinliu66-dev/erdos-273-shifted-primes/releases/tag/e273-data-1) into one folder outside a fresh checkout. The release has five ZIP files and twelve numbered parts. With the GitHub CLI, use `gh release download e273-data-1 --repo peilinliu66-dev/erdos-273-shifted-primes --dir "$DATA"` after setting `DATA` to the download folder. The five ZIP files are ordinary independent archives. The twelve files from `groves.eg.part0001` through `groves.eg.part0012` form one archive, decoded by the included Python script. Keep the numbered parts together.

From the repository root, with the virtual environment active, set `DATA` to the directory containing the downloaded files. Allow about 25 GiB for the downloads and extracted inputs together. Rebuilding intermediate arithmetic tables requires additional space.

```bash
set -eu
DATA="$(cd "${DATA:?Set DATA to the download directory}" && pwd)"
for archive in early dense tags ranks arithmetic
do
    python -m zipfile -e "$DATA/$archive.zip" .
done
python -B -X utf8 graphs/archivegroves273.py unpack "$DATA/groves.eg.part0001" .
export E273_TMP="$PWD/store"
cd graphs
python -X utf8 domaincheck273.py --schedule
python -X utf8 domaincheck273.py --witnesses
```

The data in `arithmetic.zip` supply intermediate arrays and integer coefficients for checking or rebuilding the bounds. The other four ZIP files and all numbered parts are required by the finite checks. Keep proof inputs fixed throughout the run.

## Full checks

From `graphs/`, run the following commands in order.

```bash
bash compile273.sh
python -X utf8 replay273.py --run
```

The build produces 15 integer checkers, six pricing executables and `highgain/ranktag.so`. The replay runs the origin, initial, dense, moves, pins, direct, groves and exhaustion checks. Use `--plan` to see job numbers and commands. A bounded run with `--start i --stop j` uses the half-open interval of global job numbers [i,j).

Alternatively, after compiling, the following sequence distributes independent numerical checks among workers. Adjust the worker count to available memory. The single worker shown here limits peak use. On an interrupted batch, reuse the same command with `--resume` only if the inputs, programs and schedule are unchanged. The checkpoint file must be absent on the first run.

```bash
python -X utf8 replay273.py --run --section origin
python -X utf8 replay273.py --run --section moves
python -X utf8 batchreplay273.py initial dense pins direct groves --workers 1 --checkpoint "$E273_TMP/jobs.jsonl"
python -X utf8 replay273.py --run --section exhaustion
```

The arithmetic tables are inputs. Their mathematical bounds and construction require separate verification. Exhaustion checks the coverage of the prefix tree. It cannot establish the inequalities recorded at its leaves on its own.

## Arithmetic bounds

Rebuild intermediate files in a separate work directory. The cost of an arithmetic rebuild is different from the cost of verifying an inequality given these tables.

- [High-prime batch pricing](graphs/E273-整组高段的证明.md). Section H.6 contains a short integer check of the fee bounds. Run it from `store/` after extraction.
- [Early primes and the integer pricing tables](additive/E273-Early-Rebuild.md) and [proof of the directed bounds](additive/E273-早段算术技术附录.md).
- [The first four divisor blocks](classical/E273-中段前四段技术附录.md) and [the middle-range remainder](classical/E273-中段余项技术附录.md).
- [Late-stage deductions, including the reconstruction commands in §9.3](highgain/E273-晚段扣减技术附录.md).
- [The range from 5003 onwards](classical/E273-五千零三以上的证明.md) and its [rebuild driver](classical/rerun5003.py).

The finite verification uses integer or rational comparisons. A floating-point routine can suggest an allocation. The integer code must check feasibility and recompute its cost. Variations in the suggested allocation can therefore change which tests pass on another platform. An aborted job, a missing input or a failed strict comparison means the replay has not succeeded.
