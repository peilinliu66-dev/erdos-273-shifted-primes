"""Independent finite reduction for Erdos 273. Python 3.10+, standard library only.

Rows are ordered by the low bits of (x-s)/2; bit j is x mod 9.
Compute all admissible ternary permutations in parallel as a bit set.
For each binary node test both possible matchings of its children.
No C++ tables, choice of normal form, or search logs are used.
"""
from functools import cache
from itertools import permutations, product
from math import gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def legal(m):
    return m >= 4 and all((m + 1) % k for k in range(2, isqrt(m + 1) + 1))


B = tuple(m for m in range(1, 145) if 144 % m == 0 and legal(m))
S = tuple(m for m in range(1, 144 * 11 + 1)
          if m // gcd(m, 144) in (5, 7, 11) and legal(m))


def ternary_maps():
    """Vector image[j][k] stores all permutations sending j to k."""
    image = [[0] * 9 for _ in range(9)]
    count = 0
    for first, *second in product(permutations(range(3)), repeat=4):
        for j in range(9):
            k = first[j % 3] + 3 * second[j % 3][j // 3]
            image[j][k] |= 1 << count
        count += 1
    require(count == 1296, "ternary permutation count")
    return image, (1 << count) - 1


IMAGE, ALL = ternary_maps()


@cache
def row_maps(u, v):
    """Permutations sending every set bit of u to a set bit of v."""
    if u.bit_count() > v.bit_count():
        return 0
    mask = ALL
    for j in range(9):
        if u >> j & 1:
            mask &= sum(IMAGE[j][k] for k in range(9) if v >> k & 1)
    return mask


def fits(u, v):
    """One ternary permutation must work for all eight binary leaves."""
    level = [[row_maps(x, y) for y in v] for x in u]
    while len(level) > 1:
        starts = range(0, len(level), 2)
        level = [[(level[i][j] & level[i+1][j+1]) |
                  (level[i][j+1] & level[i+1][j]) for j in starts] for i in starts]
    return bool(level[0][0])


def address(t):
    i = (t // 2) % 8
    return (i % 2) * 4 + (i // 2 % 2) * 2 + i // 4, t % 9


def board(xs):
    rows = [0] * 8
    for t in xs:
        i, j = address(t)
        rows[i] |= 1 << j
    return tuple(rows)


# Index actual boards by an inexpensive invariant. Only fits decides orbits.
reps, sizes, buckets = [], [], {}


@cache
def side(u):
    shape = tuple(sorted(x.bit_count() for x in u))
    candidates = buckets.setdefault(shape, [])
    for i in candidates:
        if fits(u, reps[i]):  # equal size, hence bijection onto the target
            return i
    i = len(reps)
    candidates.append(i)
    reps.append(u)
    sizes.append(sum(shape))
    return i


@cache
def leq(i, j):
    return i == j or (sizes[i] < sizes[j] and fits(reps[i], reps[j]))


def below(a, b):
    i, j = a
    k, l = b
    return (leq(i, k) and leq(j, l)) or (leq(i, l) and leq(j, k))


def mass(a):
    return sizes[a[0]] + sizes[a[1]]


def expand(state, m, deletions):
    for a in state:
        for r in range(m):
            k = r % 2
            new = side(tuple(x & ~y for x, y in zip(reps[a[k]], deletions[r])))
            yield tuple(sorted((new, a[1-k])))


def reduce_heads():
    full = side((511,) * 8)
    state = {(full, full)}
    print("m  orbits  minima")
    for m in B:
        deletions = [board(range(r, 144, m)) for r in range(m)]
        orbit = set(expand(state, m, deletions))
        keep = []
        for a in sorted(orbit, key=mass):
            if not any(below(b, a) for b in keep):
                keep.append(a)
        print(m, len(orbit), len(keep))
        state = set(keep)
    return state


def read(name):
    return [tuple(map(int, row.split())) for row in
            (ROOT / name).read_text(encoding="ascii").splitlines()]


def verify_heads(state):
    rows, choices = read("heads273.txt"), read("headchoices273.txt")
    require(len(state) == len(rows) == len(choices) == 303, "number of heads")
    for h, (row, a) in enumerate(zip(rows, choices)):
        require(len(a) == len(B) and all(0 <= x < m for x, m in zip(a, B)),
                ("choice", h))
        E = tuple(t for t in range(144) if all(t % m != x for m, x in zip(B, a)))
        even = tuple(t for t in E if t % 2 == 0)
        odd = tuple(t for t in E if t % 2 == 1)
        require(row == (len(E), len(even), len(odd), *E), ("uncovered", h))
        pair = tuple(sorted((side(board(even)), side(board(odd)))))
        require(pair in state, ("unexpected or repeated orbit", h))
        state.remove(pair)
    require(not state, "missing minimal orbit")
    print("Exact choices and all minimal orbits verified:", len(rows))


if __name__ == "__main__":
    print("B =", B)
    print("S =", S)
    print("d =", tuple(gcd(144, m) for m in S))
    print("j =", tuple(m // gcd(144, m) for m in S))
    verify_heads(reduce_heads())
